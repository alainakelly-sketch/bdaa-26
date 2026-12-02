"""Test GO and KEGG terms against the measured Entrez-gene universe."""

import argparse
from collections import defaultdict
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd
from scipy.stats import hypergeom


def libraries(root):
    go = pd.read_csv(root / "human_gene2go.tsv", sep="\t", dtype=str)
    go = go[go["#tax_id"].eq("9606") & go.Evidence.ne("ND")
            & ~go.Qualifier.fillna("").str.contains(r"\bNOT\b")]
    categories = {"Process": "GO BP", "Function": "GO MF", "Component": "GO CC"}
    for (category, term), rows in go.groupby(["Category", "GO_ID"]):
        yield categories[category], term, rows.GO_term.iloc[0], set(rows.GeneID)
    names = dict(pd.read_csv(root / "kegg_names.tsv", sep="\t", header=None).itertuples(index=False, name=None))
    pathways = defaultdict(set)
    with (root / "kegg_members.tsv").open() as file:
        for line in file:
            gene, pathway = line.strip().split("\t")
            pathways[pathway.removeprefix("path:")].add(gene.removeprefix("hsa:"))
    for pathway, genes in pathways.items():
        if pathway in names:
            yield "KEGG", pathway, names[pathway].removesuffix(" - Homo sapiens (human)"), genes


def bh(p_values):
    p = np.asarray(p_values)
    order = np.argsort(p)
    adjusted = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    result = np.empty_like(p)
    result[order] = np.minimum(adjusted, 1)
    return result


def plot(table, label, output):
    selected = (table[table.overlap.gt(0)].sort_values(["q_value", "p_value"])
                .groupby("library", sort=False).head(3).reset_index(drop=True))
    ticks = [f'{row.library} · {textwrap.shorten(row.term, 53)}' for row in selected.itertuples()]
    fig, ax = plt.subplots(figsize=(9.6, max(3, 0.34 * len(ticks) + 1.6)), layout="constrained")
    color = -np.log10(selected.q_value.clip(lower=np.finfo(float).tiny))
    points = ax.scatter(selected.fold_enrichment, np.arange(len(ticks)),
                        s=24 + 22 * selected.overlap, c=color, cmap="viridis",
                        norm=Normalize(0, max(1.31, color.max())), edgecolors="#233b50", linewidths=0.4)
    for index, count in enumerate(selected.overlap):
        ax.annotate(str(count), (selected.fold_enrichment.iloc[index], index),
                    xytext=(8, 0), textcoords="offset points", va="center", fontsize=8)
    ax.axvline(1, color="0.65", linestyle="--", linewidth=0.8)
    ax.set(yticks=np.arange(len(ticks)), yticklabels=ticks,
           xlabel="Observed / expected overlap", title=f"{label} · top terms by adjusted p-value")
    ax.invert_yaxis()
    ax.margins(x=0.16)
    fig.colorbar(points, ax=ax, label="−log₁₀(BH-adjusted p)")
    fig.savefig(output / f"enrichment_{label}.png", dpi=260)
    fig.savefig(output / f"enrichment_{label}.svg")
    plt.close(fig)


def run(data, shap_output, sources, output):
    output.mkdir(parents=True, exist_ok=True)
    annotation = pd.read_csv(data / "gene_info.csv", dtype={"entrez_id": str})
    mapped = annotation[annotation.entrez_id.str.fullmatch(r"[1-9]\d*", na=False)]
    universe = set(mapped.entrez_id)
    mapped[["gene", "entrez_id"]].to_csv(output / "measurable_gene_background.csv", index=False)
    symbols = mapped.set_index("entrez_id").gene.to_dict()
    terms = [(library, term_id, term, members & universe)
             for library, term_id, term, members in libraries(sources)]
    terms = [term for term in terms if 5 <= len(term[3]) <= 500]
    overview = []
    for label in ["overall", "AD", "HD", "Control"]:
        ranked = pd.read_csv(shap_output / f"held_out_{label}.csv", dtype={"entrez_id": str})
        query = set(ranked.entrez_id) & universe
        rows = []
        for library, term_id, term, members in terms:
            overlap = query & members
            expected = len(query) * len(members) / len(universe)
            rows.append({
                "library": library, "term_id": term_id, "term": term,
                "query_size": len(query), "background_size": len(universe),
                "term_size": len(members), "overlap": len(overlap),
                "expected_overlap": expected, "fold_enrichment": len(overlap) / expected,
                "p_value": hypergeom.sf(len(overlap) - 1, len(universe), len(members), len(query)),
                "overlap_entrez": ";".join(sorted(overlap)),
                "overlap_genes": ";".join(sorted(symbols[gene] for gene in overlap)),
            })
        table = pd.DataFrame(rows)
        table["q_value"] = bh(table.p_value)
        table = table.sort_values(["q_value", "p_value", "term_id"])
        table.to_csv(output / f"terms_{label}.csv", index=False)
        plot(table, label, output)
        for library, group in table.groupby("library"):
            best = group.iloc[0]
            overview.append({"ranking": label, "library": library, "query_size": len(query),
                             "tests": len(group), "significant": int(group.q_value.lt(0.05).sum()),
                             "top_term": best.term, "top_q": best.q_value})
    pd.DataFrame(overview).to_csv(output / "enrichment_summary.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/processed"))
    parser.add_argument("--shap", type=Path, default=Path("reports/final/shap"))
    parser.add_argument("--sources", type=Path, default=Path("data/processed/annotations"))
    parser.add_argument("--output", type=Path, default=Path("reports/final/enrichment"))
    args = parser.parse_args()
    run(args.data, args.shap, args.sources, args.output)

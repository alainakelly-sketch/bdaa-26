"""Explain deployed and held-out multiclass logistic scores with linear SHAP."""

import argparse
import json
from pathlib import Path

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.base import clone
from sklearn.model_selection import StratifiedKFold

LABELS = ["AD", "HD", "Control"]


def save(fig, path):
    fig.savefig(path.with_suffix(".png"), dpi=260, bbox_inches="tight")
    fig.savefig(path.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


def explain(model, train, test):
    transform = model[:-1]
    background = transform.transform(train)
    values = transform.transform(test)
    masker = shap.maskers.Independent(background, max_samples=len(train))
    explanation = shap.LinearExplainer(model[-1], masker)(values)
    np.testing.assert_allclose(
        explanation.values.sum(axis=1) + explanation.base_values,
        model.decision_function(test), atol=2e-5, rtol=2e-5,
    )
    return explanation.values, values, transform.get_feature_names_out()


def rank(values, genes, annotation, output, mode):
    scores = {"overall": np.abs(values).mean(axis=(0, 2))}
    scores.update({name: np.abs(values[:, :, i]).mean(axis=0)
                   for i, name in enumerate(LABELS)})
    for name, importance in scores.items():
        order = np.argsort(-importance, kind="stable")[:30 if name == "overall" else 20]
        table = pd.DataFrame({"gene": genes[order], "mean_abs_shap": importance[order]})
        table.insert(0, "rank", np.arange(1, len(table) + 1))
        table.merge(annotation, on="gene", validate="one_to_one").to_csv(
            output / f"{mode}_{name}.csv", index=False
        )


def plot(values, standardized, genes, x, y, output):
    for name, scores in [("overall", np.abs(values).mean(axis=(0, 2))), *[
        (label, np.abs(values[:, :, i]).mean(axis=0)) for i, label in enumerate(LABELS)
    ]]:
        n = 30 if name == "overall" else 20
        top = np.argsort(scores)[-n:]
        fig, ax = plt.subplots(figsize=(7.2, 0.235 * n + 1.5))
        ax.barh(genes[top], scores[top], color="#167182")
        ax.set(xlabel="Mean |SHAP| (logit units)", title=f"Held-out gene importance · {name}")
        ax.spines[["top", "right"]].set_visible(False)
        save(fig, output / f"importance_{name}")

    for i, label in enumerate(LABELS):
        top = np.argsort(-np.abs(values[:, :, i]).mean(axis=0))[:20]
        explanation = shap.Explanation(
            values=values[:, top, i], data=standardized[:, top],
            feature_names=genes[top].tolist(),
        )
        fig, ax = plt.subplots(figsize=(8, 6))
        shap.plots.beeswarm(explanation, max_display=20, ax=ax, plot_size=None, show=False)
        ax.set(title=f"Held-out SHAP · {label}", xlabel=f"Contribution to {label} logit")
        save(fig, output / f"shap_{label}")

    top = np.argsort(-np.abs(values).mean(axis=(0, 2)))[:30]
    mat = x.loc[y.sort_values(kind="stable").index, genes[top]]
    z = ((mat - mat.mean()) / mat.std()).T
    class_sizes = y.sort_values().value_counts(sort=False).reindex(sorted(y.unique()))
    fig, ax = plt.subplots(figsize=(10, 6))
    heatmap = plt.get_cmap("RdBu_r").copy()
    heatmap.set_bad("#bcbcbc")
    image = ax.imshow(z, aspect="auto", cmap=heatmap, vmin=-2.5, vmax=2.5)
    cumulative = np.r_[0, class_sizes.cumsum()]
    ax.set(yticks=np.arange(len(top)), yticklabels=genes[top],
           xticks=(cumulative[1:] + cumulative[:-1] - 1) / 2,
           xticklabels=LABELS, title="Expression of the top 30 held-out SHAP genes")
    for boundary in cumulative[1:-1]:
        ax.axvline(boundary - 0.5, color="black", lw=0.7)
    fig.colorbar(image, ax=ax, label="Gene-wise expression z-score")
    save(fig, output / "expression_heatmap")


def run(data, models, output):
    output.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((models / "run.json").read_text())
    x = pd.read_parquet(data / "expression_samples_x_genes.parquet")[
        manifest["best_expression_model_input_columns"]
    ].replace([np.inf, -np.inf], np.nan)
    metadata = pd.read_parquet(data / "sample_metadata.parquet")
    y = metadata.loc[x.index, "diagnosis"]
    annotation = pd.read_csv(data / "gene_info.csv", dtype={"probe": str, "entrez_id": str})
    model = joblib.load(models / "best_expression_model.joblib")
    assert list(model.classes_) == manifest["classes"]
    final, _, final_genes = explain(model, x, x)
    rank(final, final_genes, annotation, output, "final")

    tuning = pd.read_csv(models / "tuning_results.csv")
    tuning = tuning[tuning.model.eq("expression_logistic") & tuning.phase.eq("outer") & tuning["rank"].eq(1)]
    oof = pd.read_csv(models / "oof_predictions.csv")
    oof = oof[oof.model.eq("expression_logistic")].set_index("sample_id")
    splits = StratifiedKFold(5, shuffle=True, random_state=manifest["seed"])
    explained = np.zeros((len(x), x.shape[1], len(model.classes_)), dtype=np.float32)
    fold_genes = []
    for fold, (train, test) in enumerate(splits.split(x, y), 1):
        settings = json.loads(tuning[tuning.fold.eq(fold)].iloc[0].parameters)
        fitted = clone(model).set_params(**settings).fit(x.iloc[train], y.iloc[train])
        saved = oof.loc[x.index[test]]
        assert saved.fold.eq(fold).all()
        np.testing.assert_array_equal(fitted.predict(x.iloc[test]), saved.predicted)
        columns = [f"probability_{label}" for label in fitted.classes_]
        np.testing.assert_allclose(fitted.predict_proba(x.iloc[test]), saved[columns], atol=2e-6)
        values, _, genes = explain(fitted, x.iloc[train], x.iloc[test])
        positions = x.columns.get_indexer(genes)
        explained[test[:, None], positions] = values
        fold_genes.extend({"fold": fold, "gene": gene} for gene in genes)
    selected = np.flatnonzero(np.abs(explained).sum(axis=(0, 2)))
    genes = x.columns.to_numpy()[selected]
    values = explained[:, selected]
    rank(values, genes, annotation, output, "held_out")
    pd.DataFrame(fold_genes).to_csv(output / "fold_selected_genes.csv", index=False)
    expression = x.loc[:, genes]
    standardized = ((expression - expression.mean()) / expression.std()).to_numpy()
    plot(values, standardized, genes, x, y, output)
    print(f"Verified all {len(x)} held-out predictions and SHAP additivity; {len(genes)} genes contribute.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/processed"))
    parser.add_argument("--models", type=Path, default=Path("reports/modeling"))
    parser.add_argument("--output", type=Path, default=Path("reports/final/shap"))
    args = parser.parse_args()
    run(args.data, args.models, args.output)

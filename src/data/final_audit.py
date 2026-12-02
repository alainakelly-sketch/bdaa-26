"""Audit the existing processed cohort and verify saved held-out model metrics."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score

DATA = Path("data/processed")
REPORT = Path("reports/final/qc")
MODELS = Path("reports/modeling")
NAMES = ["AD", "HD", "Control"]
COLORS = ["#258483", "#d37940", "#5276a5"]


def main():
    REPORT.mkdir(parents=True, exist_ok=True)
    expression = pd.read_parquet(DATA / "expression_samples_x_genes.parquet")
    meta = pd.read_parquet(DATA / "sample_metadata.parquet")
    genes = pd.read_csv(DATA / "gene_info.csv", dtype={"entrez_id": str})
    assert expression.shape == (624, 19031)
    assert expression.index.equals(meta.index) and expression.index.is_unique
    assert expression.columns.is_unique and list(expression.columns) == genes.gene.tolist()
    assert meta.diagnosis.value_counts().sort_index().tolist() == [310, 157, 157]
    assert meta.sex_mismatch.sum() == 9 and meta.sex_unscored.sum() == 1
    assert np.isclose(expression.isna().to_numpy().mean(), 0.0123, atol=0.0001)
    decisions = pd.read_csv("reports/probe_decisions.csv")
    assert len(decisions) == 39280 and decisions.kept.sum() == len(genes)
    assert set(decisions.loc[decisions.kept, "reporterID"].astype(str)) == set(genes.probe.astype(str))
    meta["processed_missing_fraction"] = expression.isna().mean(axis=1)
    summary = meta.groupby("diagnosis").agg(
        samples=("age", "size"), age_mean=("age", "mean"), age_sd=("age", "std"),
        age_min=("age", "min"), age_max=("age", "max"),
        missing_mean=("processed_missing_fraction", "mean"),
        sex_mismatch=("sex_mismatch", "sum"), sex_unscored=("sex_unscored", "sum"),
    ).join(pd.crosstab(meta.diagnosis, meta.sex))
    summary.to_csv(REPORT / "cohort_summary.csv")
    meta.loc[meta.sex_mismatch | meta.sex_unscored, [
        "diagnosis", "sex", "age", "sex_from_expression", "sex_mismatch", "sex_unscored",
    ]].to_csv(REPORT / "flagged_samples.csv")
    print(f"Entrez coverage: {genes.entrez_id.str.fullmatch(r'[1-9][0-9]*', na=False).sum()} / {len(genes)}")
    print(summary.to_string())
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.6), layout="constrained")
    axes[0, 0].bar(NAMES, summary.samples, color=COLORS)
    axes[0, 0].bar_label(axes[0, 0].containers[0], padding=2)
    axes[0, 0].set(title="Cohort composition", ylabel="Samples", ylim=(0, 350))
    groups = list(meta.groupby("diagnosis"))
    axes[0, 1].boxplot([group.age.dropna() for _, group in groups], tick_labels=NAMES)
    axes[0, 1].set(title="Age at death by diagnosis", ylabel="Years")
    female = summary.female / summary.samples * 100
    axes[1, 0].bar(NAMES, female, label="Recorded female", color="#258483")
    axes[1, 0].bar(NAMES, 100 - female, bottom=female, label="Recorded male", color="#9cc0cd")
    axes[1, 0].legend(loc="upper right", fontsize=8)
    axes[1, 0].set(title="Recorded sex by diagnosis", ylabel="Percent of group", ylim=(0, 115))
    axes[1, 1].boxplot([group.processed_missing_fraction * 100 for _, group in groups],
                       tick_labels=NAMES)
    axes[1, 1].set(title="Processed expression missingness", ylabel="Percent missing per sample")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
    for ext in ["png", "svg"]:
        fig.savefig(REPORT / f"cohort_qc.{ext}", dpi=260)
    plt.close(fig)

    predictions = pd.read_csv(MODELS / "oof_predictions.csv")
    folds = pd.read_csv(MODELS / "fold_metrics.csv").set_index(["model", "fold"])
    classes = sorted(meta.diagnosis.unique())
    probabilities = [f"probability_{label}" for label in classes]
    assert predictions.actual.eq(predictions.sample_id.map(meta.diagnosis)).all()
    assert predictions.groupby("model").sample_id.nunique().eq(len(meta)).all()
    assert not predictions.duplicated(["model", "sample_id"]).any()
    np.testing.assert_allclose(predictions[probabilities].sum(axis=1), 1, atol=1e-6)
    for key, group in predictions.groupby(["model", "fold"]):
        accuracy = accuracy_score(group.actual, group.predicted)
        f1 = f1_score(group.actual, group.predicted, average="macro")
        auc = roc_auc_score(group.actual, group[probabilities], multi_class="ovr", labels=classes)
        np.testing.assert_allclose([accuracy, f1, auc],
                                   folds.loc[key, ["accuracy", "macro_f1", "macro_ovr_auc"]])
    logistic = folds.loc["expression_logistic", ["accuracy", "macro_f1", "macro_ovr_auc"]].mean()
    print("Verified logistic fold means:", logistic.to_dict())


if __name__ == "__main__":
    main()

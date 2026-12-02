"""Export poster figures and per-class metrics from out-of-fold predictions."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import (
    ConfusionMatrixDisplay,
    RocCurveDisplay,
    confusion_matrix,
    precision_recall_fscore_support,
    roc_auc_score,
)

MODEL_NAMES = {
    "majority": "Majority baseline",
    "age_sex": "Age and sex baseline",
    "expression_logistic": "Logistic regression",
    "expression_rbf_svm": "RBF SVM",
    "expression_random_forest": "Random forest",
    "expression_gradient_boosting": "Gradient boosting",
    "inner_cv_selection": "Inner-CV model selection",
}
CLASS_NAMES = {
    "Alzheimer's disease": "AD",
    "Huntington's disease": "HD",
    "non-demented": "Control",
}


def save_figure(fig, path):
    for extension in ("png", "svg"):
        fig.savefig(path.with_suffix(f".{extension}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def evaluate(run_dir, output):
    run = json.loads((run_dir / "run.json").read_text())
    classes = run["classes"]
    labels = [CLASS_NAMES.get(label, label) for label in classes]
    predictions = pd.read_csv(run_dir / "oof_predictions.csv")
    comparison = pd.read_csv(run_dir / "model_comparison.csv", index_col="model")
    output.mkdir(parents=True, exist_ok=True)
    rows, counts = [], []
    for model, group in predictions.groupby("model", sort=False):
        actual = group["actual"]
        predicted = group["predicted"]
        if len(group) != run["samples"] or not group["sample_id"].is_unique:
            raise ValueError(f"Expected one prediction per sample for {model}")
        matrix = confusion_matrix(actual, predicted, labels=classes)
        fig, ax = plt.subplots(figsize=(6.3, 5), layout="constrained")
        ConfusionMatrixDisplay(matrix, display_labels=labels).plot(
            ax=ax, cmap="Blues", colorbar=False
        )
        ax.set_title(MODEL_NAMES[model])
        save_figure(fig, output / f"confusion_{model}")
        fig, ax = plt.subplots(figsize=(6.4, 5.2), layout="constrained")
        precision, recall, f1, support = precision_recall_fscore_support(
            actual, predicted, labels=classes, zero_division=0
        )
        for i, diagnosis in enumerate(classes):
            binary = actual.eq(diagnosis)
            probability = group[f"probability_{diagnosis}"]
            RocCurveDisplay.from_predictions(
                binary, probability, name=labels[i], ax=ax
            )
            rows.append({
                "model": model, "diagnosis": diagnosis, "precision": precision[i],
                "recall": recall[i], "f1": f1[i], "support": support[i],
                "pooled_ovr_auc": roc_auc_score(binary, probability),
            })
            for j, prediction in enumerate(classes):
                counts.append({
                    "model": model, "actual": diagnosis, "predicted": prediction,
                    "count": matrix[i, j],
                })
        ax.plot([0, 1], [0, 1], linestyle="--", color="0.55", linewidth=1)
        ax.set_title(f"{MODEL_NAMES[model]} | One-vs-rest ROC")
        save_figure(fig, output / f"roc_{model}")

    pd.DataFrame(rows).to_csv(output / "per_class_metrics.csv", index=False)
    pd.DataFrame(counts).to_csv(output / "confusion_counts.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(13, 5.1), layout="constrained", sharey=True)
    positions = np.arange(len(comparison))
    names = [MODEL_NAMES[model] for model in comparison.index]
    for ax, (metric, title) in zip(axes, [
        ("accuracy", "Accuracy"), ("macro_f1", "Macro F1"),
        ("macro_ovr_auc", "Macro ROC AUC"),
    ]):
        ax.errorbar(
            comparison[f"{metric}_mean"], positions, xerr=comparison[f"{metric}_std"],
            fmt="o", color="#185b69", capsize=4,
        )
        ax.set(xlim=(0, 1.04), title=title, yticks=positions, yticklabels=names)
        ax.grid(axis="x", alpha=0.25)
    axes[0].invert_yaxis()
    fig.suptitle("GSE33000 | Five outer folds, mean ± standard deviation")
    save_figure(fig, output / "model_comparison")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evaluate(args.run_dir, args.output)

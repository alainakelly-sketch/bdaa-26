"""Compare classifiers with nested stratified CV on Member 1's processed data."""

import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV
from sklearn.compose import ColumnTransformer
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import SVC


def model_specs(genes, demographics, seed):
    k = sorted({min(100, genes.shape[1]), min(500, genes.shape[1])})
    baseline = ColumnTransformer([
        ("age", Pipeline([
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
        ]), ["age"]),
        ("sex", OneHotEncoder(handle_unknown="ignore"), ["sex"]),
    ])
    yield "majority", genes, DummyClassifier(strategy="prior"), {}
    yield "age_sex", demographics, Pipeline([
        ("demographics", baseline),
        ("classifier", LogisticRegression(max_iter=2000, class_weight="balanced")),
    ]), {"classifier__C": [0.1, 1, 10]}
    for name, classifier, grid in [
        ("expression_logistic", LogisticRegression(max_iter=2000, class_weight="balanced"),
         {"classifier__C": [0.01, 0.1, 1]}),
        ("expression_rbf_svm", SVC(class_weight="balanced"),
         {"classifier__C": [0.1, 1, 10], "classifier__gamma": ["scale"]}),
        ("expression_random_forest",
         RandomForestClassifier(n_estimators=150, class_weight="balanced", random_state=seed),
         {"classifier__min_samples_leaf": [1, 4]}),
        ("expression_gradient_boosting",
         HistGradientBoostingClassifier(
             max_iter=75, max_bins=63, early_stopping=False,
             class_weight="balanced", random_state=seed,
         ),
         {"select__k": [k[0]], "classifier__max_leaf_nodes": [7, 15]}),
    ]:
        pipeline = Pipeline([
            ("impute", SimpleImputer(strategy="median", keep_empty_features=True)),
            ("select", SelectKBest(f_classif)),
            ("scale", StandardScaler()),
            ("classifier", classifier),
        ])
        grid = {"select__k": k, **grid}
        if name == "expression_rbf_svm":
            calibration = StratifiedKFold(n_splits=3, shuffle=True, random_state=seed)
            pipeline = CalibratedClassifierCV(pipeline, cv=calibration, ensemble=False)
            grid = {f"estimator__{key}": value for key, value in grid.items()}
        yield name, genes, pipeline, grid


def metrics(y, predicted, probabilities, classes):
    return {
        "accuracy": accuracy_score(y, predicted),
        "balanced_accuracy": balanced_accuracy_score(y, predicted),
        "macro_f1": f1_score(y, predicted, average="macro"),
        "macro_ovr_auc": roc_auc_score(
            y, probabilities, labels=classes, multi_class="ovr", average="macro"
        ),
    }


def train(data_dir, output, jobs, seed):
    genes = pd.read_parquet(data_dir / "expression_samples_x_genes.parquet")
    metadata = pd.read_parquet(data_dir / "sample_metadata.parquet")
    if (
        not genes.index.is_unique
        or not metadata.index.is_unique
        or not genes.columns.is_unique
        or not genes.index.difference(metadata.index).empty
        or not metadata.index.difference(genes.index).empty
    ):
        raise ValueError("Expression and metadata must have the same unique sample IDs and unique columns.")
    metadata = metadata.loc[genes.index]
    y = metadata["diagnosis"]
    if y.isna().any() or y.nunique() != 3 or y.value_counts().min() < 7:
        raise ValueError("Expected three diagnoses, each with at least seven labeled samples.")
    genes = genes.replace([np.inf, -np.inf], np.nan)
    if genes.shape[1] == 0:
        raise ValueError("Expected at least one expression feature.")
    demographics = metadata[["age", "sex"]].copy()
    demographics["age"] = pd.to_numeric(demographics["age"], errors="coerce")
    demographics["sex"] = demographics["sex"].fillna("Unknown").astype(str)

    classes = np.sort(y.unique())
    outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    splits = list(outer.split(genes, y))
    specs = {name: (features, estimator, grid)
             for name, features, estimator, grid in model_specs(genes, demographics, seed)}
    scores, predictions, tuning = [], [], []
    output.mkdir(parents=True, exist_ok=True)

    def fit(name, indices, phase, fold):
        features, estimator, grid = specs[name]
        search = GridSearchCV(
            estimator, grid, scoring="f1_macro",
            cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=seed),
            n_jobs=jobs, error_score="raise",
        )
        search.fit(features.iloc[indices], y.iloc[indices])
        print(f"{phase} fold {fold} {name}: inner macro F1 {search.best_score_:.4f}", flush=True)
        for row in pd.DataFrame(search.cv_results_).itertuples():
            tuning.append({
                "phase": phase, "fold": fold, "model": name,
                "parameters": json.dumps(row.params, sort_keys=True),
                "mean_macro_f1": row.mean_test_score,
                "std_macro_f1": row.std_test_score, "rank": row.rank_test_score,
            })
        return search

    for fold, (training, held_out) in enumerate(splits, start=1):
        searches = {name: fit(name, training, "outer", fold) for name in specs}
        winner = max(searches, key=lambda name: searches[name].best_score_)
        for name, search in searches.items():
            test = specs[name][0].iloc[held_out]
            predicted = search.predict(test)
            probabilities = search.predict_proba(test)
            actual = y.iloc[held_out]
            labels = [name, "inner_cv_selection"] if name == winner else [name]
            for label in labels:
                scores.append({
                    "model": label, "fold": fold, "fitted_model": name,
                    **metrics(actual, predicted, probabilities, classes),
                })
                frame = pd.DataFrame({
                    "sample_id": actual.index, "actual": actual.to_numpy(),
                    "predicted": predicted, "model": label,
                    "fitted_model": name, "fold": fold,
                })
                for index, diagnosis in enumerate(search.classes_):
                    frame[f"probability_{diagnosis}"] = probabilities[:, index]
                predictions.append(frame)

    final = {name: fit(name, np.arange(len(y)), "full_dataset", 0) for name in specs}
    winner = max(final, key=lambda name: final[name].best_score_)
    artifact = final[winner].best_estimator_
    joblib.dump(artifact, output / "best_model.joblib", compress=3)
    # Provide a gene-based handoff even when the selected model uses demographics.
    expression_winner = max(
        (name for name in final if name.startswith("expression_")),
        key=lambda name: final[name].best_score_,
    )
    expression = final[expression_winner].best_estimator_
    joblib.dump(expression, output / "best_expression_model.joblib", compress=3)
    feature_pipeline = expression
    if isinstance(expression, CalibratedClassifierCV):
        feature_pipeline = expression.calibrated_classifiers_[0].estimator
    joblib.dump(feature_pipeline[:-1], output / "expression_preprocessing.joblib", compress=3)
    joblib.dump(feature_pipeline.named_steps["classifier"],
                output / "expression_classifier.joblib", compress=3)
    selected = genes.columns[feature_pipeline.named_steps["select"].get_support()]
    annotation_path = data_dir / "gene_info.csv"
    selection = pd.DataFrame({"gene": selected})
    if annotation_path.is_file():
        selection = selection.merge(
            pd.read_csv(annotation_path, dtype={"entrez_id": str}),
            on="gene", how="left", validate="one_to_one",
        )
    selection.to_csv(output / "selected_expression_features.csv", index=False)
    fold_scores = pd.DataFrame(scores)
    fold_scores.to_csv(output / "fold_metrics.csv", index=False)
    summary = fold_scores.groupby("model")[[
        "accuracy", "balanced_accuracy", "macro_f1", "macro_ovr_auc",
    ]].agg(["mean", "std"])
    summary.columns = ["_".join(column) for column in summary.columns]
    summary.sort_values("macro_f1_mean", ascending=False).to_csv(output / "model_comparison.csv")
    pd.concat(predictions, ignore_index=True).to_csv(output / "oof_predictions.csv", index=False)
    pd.DataFrame(tuning).to_csv(output / "tuning_results.csv", index=False)
    manifest = {
        "seed": seed, "samples": len(y), "expression_features": genes.shape[1],
        "classes": classes.tolist(), "best_model": winner,
        "best_model_parameters": final[winner].best_params_,
        "best_model_input_columns": specs[winner][0].columns.tolist(),
        "best_expression_model": expression_winner,
        "best_expression_model_parameters": final[expression_winner].best_params_,
        "best_expression_model_input_columns": genes.columns.tolist(),
    }
    (output / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(summary.round(4).to_string())
    print(f"Final model: {winner}. Results: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data/processed"))
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    train(args.data_dir, args.output_dir, args.jobs, args.seed)

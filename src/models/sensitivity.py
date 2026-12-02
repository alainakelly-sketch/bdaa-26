"""Run demographic benchmarks and a nested logistic rerun excluding QC flags."""

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from train import metrics


def evaluate(name, x, y, estimator, parameters, output):
    outer = StratifiedKFold(5, shuffle=True, random_state=42)
    rows = []
    for fold, (train, test) in enumerate(outer.split(x, y), 1):
        inner = StratifiedKFold(5, shuffle=True, random_state=42)
        model = GridSearchCV(estimator, parameters, cv=inner, n_jobs=4,
                             scoring="f1_macro", error_score="raise")
        model.fit(x.iloc[train], y.iloc[train])
        rows.append({"model": name, "fold": fold, "samples": len(x),
                     **metrics(y.iloc[test], model.predict(x.iloc[test]),
                               model.predict_proba(x.iloc[test]), model.classes_)})
        print(f"{name} fold {fold} complete", flush=True)
    output.extend(rows)


def main():
    data = Path("data/processed")
    meta = pd.read_parquet(data / "sample_metadata.parquet")
    genes = pd.read_parquet(data / "expression_samples_x_genes.parquet")
    meta = meta.loc[genes.index]
    logistic = LogisticRegression(class_weight="balanced", max_iter=2000)
    age = Pipeline([("impute", SimpleImputer(strategy="median")), ("scale", StandardScaler())])
    sex = OneHotEncoder(handle_unknown="ignore")
    rows = []
    for feature, transformer in [("age", age), ("sex", sex)]:
        model = Pipeline([("preprocess", ColumnTransformer([(feature, transformer, [feature])])),
                          ("classifier", logistic)])
        evaluate(f"{feature}_only", meta[[feature]], meta.diagnosis, model,
                 {"classifier__C": [0.1, 1, 10]}, rows)
    keep = ~(meta.sex_mismatch | meta.sex_unscored)
    pipeline = Pipeline([
        ("impute", SimpleImputer(strategy="median", keep_empty_features=True)),
        ("select", SelectKBest(f_classif)),
        ("scale", StandardScaler()),
        ("classifier", logistic),
    ])
    evaluate("expression_logistic_without_flags", genes.loc[keep].replace([np.inf, -np.inf], np.nan),
             meta.loc[keep, "diagnosis"], pipeline,
             {"select__k": [100, 500], "classifier__C": [0.01, 0.1, 1]}, rows)
    results = pd.DataFrame(rows)
    results.to_csv("reports/final/qc/sensitivity_folds.csv", index=False)
    means = results.groupby("model")[["accuracy", "macro_f1", "macro_ovr_auc"]].agg(["mean", "std"])
    means.columns = ["_".join(col) for col in means.columns]
    means.to_csv("reports/final/qc/sensitivity_summary.csv")
    print(means.to_string())


if __name__ == "__main__":
    main()

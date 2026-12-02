# Modeling handoff

## Member 3 · SHAP and gene interpretation

- Load `reports/modeling/best_expression_model.joblib` and read `run.json`
  for the estimator family, ordered input columns, and class order. Rebuild
  Member 1's expression Parquet as described in the README, then select those
  columns in the indicated order.
- `expression_preprocessing.joblib` transforms the expression matrix into the
  model's fitted feature space. Use `selected_expression_features.csv` for
  the corresponding ordered gene names and available probe and Entrez IDs.
  `expression_classifier.joblib` is the estimator on that transformed space.
  Its output is uncalibrated if the selected model is the SVM. To explain
  calibrated probabilities, use the complete pipeline's `predict_proba`.
- For a tree estimator, use a compatible SHAP TreeExplainer on the transformed
  features. For logistic regression, use LinearExplainer on the transformed
  features to explain per-class logit scores. For probabilities, use the
  complete probability pipeline with a model-agnostic
  explainer and a small representative background sample. Record the output
  scale and class order. Rank genes by mean absolute SHAP per class and retain
  the direction of effects in the plots. The selected-gene list is an input
  list, and the SHAP ranking is a separate analysis.
- Treat explanations of the full-cohort fit as descriptive. For out-of-sample
  explanations, refit the pipeline within the outer splits and explain the
  held-out samples. For enrichment, document the gene identifier mapping and
  the tested gene universe. SHAP describes associations used by the model.

## Member 4 · Scientific poster

- Use `reports/modeling/model_comparison.svg` and the expression winner's
  confusion and ROC figures. PNG copies are available beside the editable SVGs.
- Use `model_comparison.csv` for outer-fold means and standard deviations,
  `per_class_metrics.csv` for class-level results, and `oof_predictions.csv`
  for independent recalculation. Each row is held out from the fit that made
  its prediction. Label ROC curves as pooled out-of-fold one-vs-rest curves.
- Explain class imbalance, possible age and sex confounding, preprocessing
  performed on the full cohort, and the lack of external validation. Describe
  this as classification of postmortem study samples.

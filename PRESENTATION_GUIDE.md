# BDAA presentation guide

## 30-second summary

“We asked whether gene expression in the prefrontal cortex can distinguish
Alzheimer’s disease, Huntington’s disease, and non-demented controls. We used
624 postmortem samples and tested four machine-learning models with nested
cross-validation. Logistic regression performed best, with 92.95% accuracy.
Held-out SHAP highlighted SWAP70, KMT2D, OTP, and BOLA3, among other genes, but
no pathway passed multiple-testing correction. The result is evidence of
predictive patterns in this cohort. It still needs validation in another cohort.”

## Two-minute talk

**0:00–0:25 · Question and cohort.** “AD and HD are different disorders, but both
affect the brain. We asked whether the patterns of gene activity in one brain
region distinguish the two diseases from each other and from controls. GEO
GSE33000 contains 310 AD samples, 157 HD samples, and 157 controls, all collected
after death.”

**0:25–0:55 · Method.** “We started with 19,031 measured genes. We reserved one
fifth of the samples for testing, tuned model settings on smaller splits within
the remaining samples, and repeated this for five test groups. Imputation and
feature selection learned from training data in each split. We left sample IDs
out because their order reveals the diagnosis.”

**0:55–1:20 · Results.** “Logistic regression was best at 92.95% accuracy and
0.928 macro F1. An age-and-sex model reached 68.74%. The expression model was
more predictive than that demographic baseline, though it could still use
expression patterns associated with age or sex. Recall exceeded 91% for each
group.”

**1:20–2:00 · Biology and conclusion.** “We explained each held-out prediction
with the same fold model that made it. High-ranked genes have roles in actin
regulation and immune-cell biology, gene regulation, or mitochondrial metabolism.
No GO or KEGG pathway survived correction. That gives follow-up hypotheses.
These are postmortem samples from one study. A separate cohort is needed before
we can say whether the model generalizes.”

## Five-minute talk

**0:00–0:45 · Motivation.** “Alzheimer’s disease is a common cause of dementia.
Huntington’s disease is inherited and caused by an expansion in the HTT gene.
Although they differ, both involve progressive changes in brain function.
We tested whether molecular measurements in postmortem tissue show enough
different patterns for a classifier to distinguish the three study groups.”
[NIA on AD](https://www.nia.nih.gov/health/alzheimers-and-dementia/what-alzheimers-disease) · [NINDS on HD](https://www.ninds.nih.gov/health-information/disorders/huntingtons-disease)

**0:45–1:25 · Data and QC.** “Each tissue sample was measured against a shared
reference pool. We used the log₂ sample-to-pool ratios and kept one probe
per gene based on variability after missingness and annotation filters.
We verified the 624 by 19,031 matrix and left missing values for the model
to handle. The groups differed in age and sex. Nine samples had disagreement
between recorded sex and a gene-expression check, and one could not be scored.
We kept them in the main analysis and reran logistic regression without them.”

**1:25–2:35 · Model comparison.** “Our outer folds give a fairer comparison by
holding back samples for testing. The inner folds try settings like the number
of genes and the amount of regularization using only the outer training data.
Logistic regression scores each class by a weighted sum. An RBF SVM draws a
curved boundary between groups. Random forest averages many trees. Gradient
boosting adds trees in sequence to correct earlier errors. We compared these
with a model that chose the most common category and one that used age and sex.
Logistic regression was best on the outer folds, with 92.95% accuracy, 0.928
macro F1, and 0.986 macro ROC AUC. It selected 500 genes in the final refit.
The flags-excluded analysis reached 92.83%; it used a smaller cohort and fresh
splits, so treat it as a sensitivity check.”

**2:35–3:55 · Explainability and enrichment.** “A SHAP value measures how much a
gene pushes a score up or down relative to a reference. We reconstructed each
outer-fold model and verified that its predictions matched the saved results.
SWAP70 was highest overall and for AD. OTP was highest for HD, and RANBP1 was
highest for controls. SWAP70 has roles associated with the actin cytoskeleton
and immune cells. BOLA3 is involved in mitochondrial iron–sulfur cluster
maturation. OTP and other homeobox genes point toward gene regulation as a
topic for further study. To ask whether those genes cluster within recognized
pathways, we compared the short top-gene lists with the 19,031 measurable genes.
We corrected for thousands of tests. No term passed. Two complement-related
genes produced the closest control-specific signals, which remained exploratory.”

**3:55–5:00 · Limits and takeaway.** “We identified a strong expression pattern
in the study tissue. Age, sex, tissue cell mixture, sample labels, or processing
order could explain some of the signal. There were many more genes than samples,
and the initial probe filtering used the full dataset. All measurements share a
reference pool. The study used one postmortem cohort and did not test a practical
clinical sample type. Prediction, biological association, and causation are
different questions. The next test would use a separate cohort and check whether
the classifier works across similar ages, sexes, and measurement conditions.”

## Team roles

| Role | Contribution to describe |
| --- | --- |
| Member 1 · Data engineering | Built expression and diagnosis tables from GEO and ArrayExpress, mapped probe identifiers, and documented missingness and QC flags. |
| Member 2 · Modeling | Built six model comparisons, nested validation and tuning, saved the selected model, and created the held-out predictions. |
| Member 3 · Explainability | Verified fold-specific explanations, ranked genes, researched gene functions, and tested GO and KEGG enrichment. |
| Member 4 · Evaluation and integration | Assembled performance, QC and pathway figures, documented reproducibility, and laid out and checked the scientific poster. |

## Questions judges may ask

| Question | Suggested response |
| --- | --- |
| Why use two levels of cross-validation? | We choose settings using training folds inside an outer split. Then a separate set of samples checks how those choices perform. |
| How did you avoid leakage? | Sample IDs never entered the predictors, and imputation, scaling, and supervised selection were learned in training splits. Earlier probe filtering was cohort-wide, which limits a strictly end-to-end interpretation. |
| Could age and sex explain the result? | They are important confounders. Age alone achieved 66.17% accuracy, sex alone 47.75%, and together 68.74%. Expression may also encode age or sex, so the higher expression score does not remove that concern. |
| Why did the simpler model win? | With hundreds of samples and many correlated genes, a regularized linear classifier can be sufficient. This comparison only establishes its performance for these data and tuning grids. |
| What does a SHAP result mean? | It describes a contribution to a model score relative to a training-background baseline. It cannot identify a cause or tell us which cell type drove the signal. |
| Why report enrichment when it was negative? | We asked whether gene sets appeared more often than expected under a defined background. Correcting for thousands of tests gave no supported pathway claims. Individual genes remain candidates for follow-up. |
| Why do some pathway names mention unrelated diseases? | Databases often reuse shared modules across pathways. A handful of overlapping genes does not mean another disease was present. |
| What about questionable samples? | Removing ten flags or unscored samples gave 92.83% accuracy on 614 samples. That suggests the headline result did not depend strongly on including those ten, within this study design. |
| Could this diagnose a living patient? | We studied postmortem BA9 tissue using one cohort and no external clinical validation. A usable diagnostic model would require different evidence and a clinically accessible sample. |

## Glossary

- **Gene expression** is the measured abundance of RNA associated with a gene.
- **Probe** is a microarray feature designed to measure particular RNA sequences.
- **Shared reference pool** is the common reference against which tissue
  intensities were expressed.
- **Imputation** is replacing missing values using an estimate from training data.
- **ANOVA feature selection** ranks genes by how strongly their sample values
  differ across training diagnoses.
- **Stratification** keeps similar class proportions in each split.
- **Regularization** penalizes large model weights to control overfitting.
- **Logit** is a class score before conversion into a probability.
- **Recall** is the fraction of actual class members correctly identified.
- **Precision** is the fraction of predictions for a class that are correct.
- **Macro F1** averages a precision-and-recall score equally across diagnoses.
- **ROC AUC** measures ranking quality. In one-vs-rest ROC, each diagnosis is
  compared against the other two.
- **SHAP** attributes a model output to individual input features relative to a baseline.
- **Enrichment** checks whether a list overlaps a known gene set more than expected.
- **BH-adjusted q-value** accounts for testing many hypotheses.

[Scientific findings and citations](BIOLOGICAL_FINDINGS.md) · [Poster](reports/final/poster/BDAA_GSE33000.pdf)

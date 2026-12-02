# GSE33000 predictive modeling methods

## Data

The inputs are Member 1's 624-sample by 19,031-gene expression matrix, sample
metadata, and gene annotations. Expression values are already log2 ratios.
Sample IDs align the two Parquet files. The expression models use only gene
columns. Age and recorded sex enter a separate demographic baseline. QC flags
are retained in metadata, and all 624 samples are included.

## Model selection and evaluation

Five shuffled, stratified outer folds use identical splits for every model.
Each outer fold holds back roughly one fifth of each diagnosis for evaluation.
Five stratified inner folds use only the remaining samples to choose each
model's hyperparameters by macro F1. The selected settings are fitted again
on the entire outer training set and generate predictions on the outer holdout.
Each sample contributes one held-out prediction per method.

The methods are a majority-class baseline, age-and-sex logistic regression,
expression logistic regression, an RBF support vector machine, random forest,
and histogram-based gradient boosting. Expression pipelines fit median
imputation, supervised ANOVA feature selection, and scaling inside each training
split. Logistic regression, SVM, and random forest compare 100 and 500 genes.
Gradient boosting uses 100 genes and compares two tree sizes. SVM probabilities
use three-fold calibration of the entire expression pipeline within each fit.
The default seed is 42.

The inner-selection row evaluates the procedure of choosing a model family by
inner CV. The final model and best expression model are selected by the
prespecified macro-F1 criterion in a fresh five-fold CV on all 624 samples,
then refitted on all 624 for handoff. Their fitted predictions on these samples
are inappropriate for measuring generalization. Use the out-of-fold CSV for
performance and the saved pipelines for explaining the final fit.

## Interpretation

Mean accuracy, macro F1, and macro one-vs-rest ROC AUC summarize the five outer
folds. Macro metrics give the diagnoses equal weight. Error bars show standard
deviation across folds. Per-class precision, recall, F1, confusion counts, and
ROC curves pool each sample's held-out prediction. Pooled ROC AUC and the mean of
fold AUCs are different summaries.

Member 1's missingness and IQR probe filters were computed across the cohort
before modeling. The evaluation estimates performance conditional on that v1
matrix. Fully nested raw-data validation would also refit those filters within
training splits. Random stratification retains shared cohort and possible
processing-order effects. The demographic baseline measures signal available
from age and sex. It cannot establish that the expression signal is independent
of those variables. An external cohort would be needed for broader validation.

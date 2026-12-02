# Presentation notes · Member 2

“My part was to test whether the gene-expression measurements could tell our
three groups apart. I compared four models using gene expression and two simple
baselines. One baseline always chose the most common diagnosis. The other only
used age and recorded sex, because those traits differed across groups.”

“Logistic regression gives each gene a weight. The SVM can draw a curved
boundary between groups. Random forest combines many trees that vote, and
gradient boosting builds trees in sequence to improve earlier predictions.”

“I used five outer folds. Think of them as five turns taking a test with a
different set of questions. On each turn, I set aside one group of samples as
the test set. I used five smaller splits inside the training data to try model
settings. Once I had picked the settings, I evaluated them on the samples I'd
set aside. That gave every person in the dataset a prediction from a model
that hadn't trained on their sample.”

“The model learned how to fill missing values and choose genes using training
data for each split. I also left sample IDs out because their order reveals the
diagnosis. Our teammate's earlier probe filtering did use the whole cohort,
so our result measures performance starting from that cleaned matrix.”

“Accuracy tells us how many predictions were correct. Macro F1 gives all three
diagnoses equal weight and balances how many predicted cases were right with
how many actual cases we found. ROC AUC shows how well the model ranks samples
for each diagnosis against the other two. The confusion matrix shows which
groups the model mixed up.”

“After evaluation, I fitted the selected model on all 624 samples so our
explainability lead could inspect it. The held-out predictions and figures went
to our poster lead. This study tells us about patterns in these postmortem
samples. We would need a separate cohort to know how well the model generalizes.”

## Result to say aloud

“Our selected gene-expression model was logistic regression. It classified 92.9% of samples correctly on average in the five held-out groups. Its macro F1 was 0.928, and its macro ROC AUC was 0.986. When I pooled all the held-out predictions, recall was 93.5% for AD, 93.6% for HD, 91.1% for controls.”

# Biological findings from GSE33000

## What the model found

An expression-only logistic model classified postmortem dorsolateral prefrontal
cortex samples into AD, HD, and non-demented controls with 92.95% mean held-out
accuracy. We explained **all 624 held-out predictions** by reconstructing the five
outer-fold logistic fits from the saved parameters. Predicted classes and
probabilities were checked against the original exports. For each outer fold,
the SHAP background is its training data after median imputation, ANOVA feature
selection, and scaling. Independent linear SHAP attributes the class score on
the unnormalized logit scale. The baseline is the expected score for the fold's
background and the attributions plus that baseline reproduce the model score.

Rankings use mean absolute SHAP over all held-out samples, averaged over the
three logits for the overall ranking. A gene that was omitted by a fold's
feature selector contributes zero in that fold. There were 677 genes with
nonzero contributions across folds, with 500 features retained for the
separately fitted full-cohort model. The class rankings describe a class score
across all samples. Positive SHAP pushes that class score above its baseline
contribution, and softmax probabilities also depend on the other two scores.
The `final_*.csv` tables describe the full-cohort fit using the full cohort as
background. The poster and enrichment use the held-out rankings.

| Ranking | Leading held-out genes in order |
| --- | --- |
| Overall | SWAP70, MLL2 (KMT2D), OTP, BOLA3, HOPX |
| AD score | SWAP70, MLL2 (KMT2D), BOLA3, HOPX, TRABD |
| HD score | OTP, SWAP70, HOXD11, HOXC10, HOXA10 |
| Control score | RANBP1, HOPX, RPL41, TCEAL8, BOLA3 |

The old array symbol **MLL2** is resolved here by Entrez **8085**, whose current
symbol is **KMT2D**. Use Entrez IDs for joins and the array symbols when aligning
features to the fitted model. [NCBI Gene 8085](https://www.ncbi.nlm.nih.gov/gene/8085)

## What the leading genes suggest

- Immune and cytoskeletal biology. **SWAP70**, the top overall and AD-score
  feature, has annotated actin-regulatory activity and a predicted role in
  immunoglobulin isotype switching. This motivates an immune or cell-composition
  hypothesis. Bulk cortex expression and the current analysis cannot establish
  neuroinflammation. [NCBI Gene 23075](https://www.ncbi.nlm.nih.gov/gene/23075)
- Mitochondrial metabolism. **BOLA3**, fourth overall and third for AD, supports
  iron–sulfur cluster maturation, lipoate-dependent enzyme activity, and
  mitochondrial respiratory complex assembly. This gives a specific candidate
  connection to mitochondrial and cellular metabolism. The study did not
  measure respiratory function or oxidative stress. [NCBI Gene 388962](https://www.ncbi.nlm.nih.gov/gene/388962) · [Cameron et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21944046/)
- Gene regulation and development. **KMT2D** methylates histone H3 lysine 4.
  **OTP** is a homeobox transcription factor annotated for potential roles in
  brain development. **HOXD11**, **HOXC10**, and **HOXA10** are developmental
  transcription factors. These findings suggest that transcriptional state
  merits follow-up. They do not establish neuronal loss or developmental
  changes in the sampled brains. [KMT2D](https://www.ncbi.nlm.nih.gov/gene/8085) · [OTP](https://www.ncbi.nlm.nih.gov/gene/23440) · [HOXD11](https://www.ncbi.nlm.nih.gov/gene/3237) · [HOXC10](https://www.ncbi.nlm.nih.gov/gene/3226) · [HOXA10](https://www.ncbi.nlm.nih.gov/gene/3206)
- **RANBP1**, the top control-score feature, regulates Ran-dependent nuclear
  transport. **RPL41** is part of the 60S ribosomal subunit. **HOPX** is an
  atypical homeodomain protein with transcriptional regulatory roles.
  These are cellular functions represented among predictors. SHAP ranks
  do not show that nuclear transport or translation is protective. [RANBP1](https://www.ncbi.nlm.nih.gov/gene/5902) · [RPL41](https://www.ncbi.nlm.nih.gov/gene/6171) · [HOPX](https://www.ncbi.nlm.nih.gov/gene/84525)

We found candidate links to immune regulation, mitochondrial metabolism, and
gene regulation at the individual-gene level. The analysis did not establish
synaptic dysfunction, oxidative stress, protein aggregation, neuronal
degeneration, or any disease mechanism as an enriched process. Tissue cell
composition, disease stage, demographics, and technical effects remain
plausible explanations for some associations.

## GO and KEGG enrichment

We tested four prespecified held-out lists (30 overall and 20 per class)
against the 19,031 distinct measurable Entrez genes in the processed matrix,
including measured genes without annotations. We used the NCBI human
`gene2go` associations (excluding explicit NOT and ND) and human KEGG REST
pathway memberships. We intersected each term with the measurable background
and retained terms with 5–500 genes, including terms with zero query overlap.
We used a one-sided hypergeometric test and Benjamini–Hochberg correction
across all 7,436 eligible terms within each list (4,514 GO biological
process, 1,569 molecular function, 988 cellular component, 365 KEGG).
The four rankings overlap and are reported as separate exploratory families.
The test assumes equal selection probability under its null. Co-expression,
probe ascertainment, and data-driven feature selection limit mechanistic
interpretation. Version fingerprints and download instructions are in the README.

**No term met q < 0.05 in any list.** The closest control-score terms were
GO positive regulation of apoptotic cell clearance and complement binding
(q = 0.0725 for each). Both overlapped C4A and C4B. These are exploratory leads
and require independent validation. KEGG reported no corrected hits. Pathway
names often label shared gene modules, including names derived from other diseases.
The plots show the best terms even when none are significant.
[Enrichment tables and plots](reports/final/enrichment) · [NCBI Gene annotations](https://ftp.ncbi.nlm.nih.gov/gene/DATA/) · [GO](https://geneontology.org/) · [KEGG API](https://www.kegg.jp/kegg/rest/keggapi.html)

## In everyday language

The classifier paid particular attention to measurements from several genes
that help cells organize their scaffolding, regulate which genes are active,
or maintain mitochondria. That tells us where to look next. When we tested
whether the top genes consistently clustered into known biological pathways
and accounted for thousands of comparisons, none cleared our statistical
threshold. The expression patterns can help distinguish groups in this
dataset, while the underlying causes remain an open question.

[Original GSE33000 study](https://pubmed.ncbi.nlm.nih.gov/25080494/) · [SHAP method](https://proceedings.neurips.cc/paper_files/paper/2017/hash/8a20a8621978632d76c43dfd28b67767-Paper.pdf) · [Ranked tables and figures](reports/final/shap)

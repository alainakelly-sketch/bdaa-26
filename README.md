Can gene-expression patterns in the dorsolateral prefrontal cortex distinguish Alzheimer’s disease, Huntington’s disease, and non-demented controls?

https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33000/matrix/

## GSE33000 modeling results

Results are means ± standard deviations across five outer holdout folds.
The ROC AUC uses macro one-vs-rest averaging.

| Method | Accuracy | Macro F1 | Macro ROC AUC |
| --- | ---: | ---: | ---: |
| Expression logistic regression | 0.929 ± 0.030 | 0.928 ± 0.032 | 0.986 ± 0.010 |
| Inner-CV model selection | 0.929 ± 0.030 | 0.928 ± 0.032 | 0.986 ± 0.010 |
| Expression RBF SVM | 0.917 ± 0.027 | 0.914 ± 0.026 | 0.976 ± 0.015 |
| Expression gradient boosting | 0.891 ± 0.034 | 0.888 ± 0.034 | 0.964 ± 0.014 |
| Expression random forest | 0.878 ± 0.045 | 0.874 ± 0.046 | 0.965 ± 0.016 |
| Age and sex baseline | 0.687 ± 0.035 | 0.652 ± 0.041 | 0.850 ± 0.029 |
| Majority baseline | 0.497 ± 0.002 | 0.221 ± 0.001 | 0.500 ± 0.000 |

The final fitted model selected by full-cohort CV was **Expression logistic regression**. The fitted expression pipeline retained 500 genes.
Each accuracy estimate uses predictions from models fitted without the
samples they were asked to classify.

Member 1's earlier probe filtering used the full cohort. Age and sex are
potential confounders, and technical effects may persist across random
folds. This analysis has no independent cohort validation.

The [results directory](reports/modeling) contains fitted pipelines,
selected genes, held-out predictions and probabilities, tuning results,
per-class scores, and SVG and PNG figures.

## Reproduce the modeling analysis

Use Python 3.12. On the prepared Cloud environment the interpreter is
`/workspace/.venvs/bdaa-26/bin/python`. To recreate it elsewhere, run these
commands from the checkout root.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-modeling.txt
python -m pip check
```

Use the team's existing processed files in `data/processed` if available.
Otherwise, download and verify the public raw files, then run Member 1's
preprocessor in a staging directory so the checked-in QC reports stay intact.

```bash
set -euo pipefail
repo="$PWD"
mkdir -p data/raw data/processed
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
mkdir -p "$stage"/{configs,reports,data}
mkdir "$stage/raw"
curl -fsSL --retry 2 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33000/suppl/GSE33000_raw_data.txt.gz |
  gzip -dc > "$stage/raw/GSE33000_raw_data.txt"
curl -fsSL --retry 2 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4372/annot/GPL4372.annot.gz |
  gzip -dc > "$stage/raw/GPL4372.annot"
curl -fsSL --retry 2 https://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/GEOD/E-GEOD-33000/E-GEOD-33000.sdrf.txt   -o "$stage/raw/E-GEOD-33000.sdrf.txt"
(
  cd "$stage/raw"
  sha256sum -c <<'SHA256'
31d313892b231592c6f28e25dd570da7615a5ddf85a5b73560e294588414a762  GSE33000_raw_data.txt
8636f5a9acaf88431595ccde8f09b0f1e5209d8a52595fcf6f1a78b11f8becc7  GPL4372.annot
39335d0429fd5d4ffd02cceffb731c75c847316e0216888a44dbf48ddf18f482  E-GEOD-33000.sdrf.txt
SHA256
)
cp -n "$stage"/raw/* data/raw/
ln -s "$stage/raw" "$stage/data/raw"
ln -s "$repo/data/processed" "$stage/data/processed"
cp configs/data_config.yaml "$stage/configs/"
cp reports/{sample_qc,sex_check}.csv "$stage/reports/"
(cd "$stage" && python "$repo/src/data/preprocess.py")
```

The expected matrix has 624 samples by 19,031 genes and about 1.23% missing
values. The three class counts are 310 AD, 157 HD, and 157 controls. The
metadata retains nine sex-discordance flags and one unscored sample.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/models/train.py --data-dir data/processed \
  --output-dir data/processed/modeling --jobs 4 --seed 42
MPLCONFIGDIR=/tmp/bdaa-matplotlib python src/evaluation/metrics.py \
  data/processed/modeling data/processed/modeling
```

See [modeling methods](reports/modeling_methods.md) for the fold design and
limitations, [team handoff](reports/modeling_handoff.md) for SHAP and poster
artifacts, and [presentation notes](reports/modeling_presentation.md) for a
plain-language explanation.

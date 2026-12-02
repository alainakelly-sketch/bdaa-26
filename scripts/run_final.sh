#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python_bin="${PYTHON_BIN:-python}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/bdaa-matplotlib}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/bdaa-cache}"

annotations=data/processed/annotations
mkdir -p "$annotations"
if [[ ! -s "$annotations/human_gene2go.tsv" ]]; then
  curl -fsSL --retry 2 https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz |
    gzip -dc | awk -F '\t' 'NR == 1 || $1 == 9606' > "$annotations/human_gene2go.tsv.part"
  mv "$annotations/human_gene2go.tsv.part" "$annotations/human_gene2go.tsv"
fi
for entry in names members; do
  if [[ ! -s "$annotations/kegg_${entry}.tsv" ]]; then
    endpoint=list
    if [[ "$entry" == members ]]; then endpoint=link; fi
    curl -fsSL --retry 2 "https://rest.kegg.jp/$endpoint/pathway/hsa" \
      -o "$annotations/kegg_${entry}.tsv.part"
    mv "$annotations/kegg_${entry}.tsv.part" "$annotations/kegg_${entry}.tsv"
  fi
done
sha256sum "$annotations"/{human_gene2go.tsv,kegg_names.tsv,kegg_members.tsv}

"$python_bin" src/data/final_audit.py
"$python_bin" src/features/explainability.py
"$python_bin" src/features/enrichment.py
"$python_bin" src/models/sensitivity.py
"$python_bin" src/poster/build.py
office_profile=$(mktemp -d)
trap 'rm -rf "$office_profile"' EXIT
poster=reports/final/poster/BDAA_GSE33000
pdf_settings='pdf:impress_pdf_Export:{"UseLosslessCompression":{"type":"boolean","value":"true"},"ReduceImageResolution":{"type":"boolean","value":"false"}}'
soffice "-env:UserInstallation=file://$office_profile" --headless --convert-to "$pdf_settings" \
  --outdir reports/final/poster "$poster.pptx"
pdftoppm -png -r 100 -singlefile "$poster.pdf" "$poster"
"$python_bin" -m unittest discover -s tests

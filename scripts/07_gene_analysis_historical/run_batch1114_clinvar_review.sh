#!/usr/bin/env bash
set -euo pipefail
# Run from the extracted ZIP folder inside your existing Rutgers TS project.
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$BASE"
command -v bcftools >/dev/null || { echo "bcftools not found. Load the environment used in the earlier pipeline." >&2; exit 1; }
mkdir -p clinvar_reference
NAME=clinvar_20261025.vcf.gz
ROOT=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38
if [[ ! -s clinvar_reference/$NAME ]]; then
    curl -fL --retry 3 --connect-timeout 30 -o "clinvar_reference/$NAME.partial" "$ROOT/$NAME"
    mv "clinvar_reference/$NAME.partial" "clinvar_reference/$NAME"
fi
if [[ ! -s clinvar_reference/$NAME.tbi ]]; then
    curl -fL --retry 3 --connect-timeout 30 -o "clinvar_reference/$NAME.tbi.partial" "$ROOT/$NAME.tbi"
    mv "clinvar_reference/$NAME.tbi.partial" "clinvar_reference/$NAME.tbi"
fi
bcftools view -h "clinvar_reference/$NAME" >/dev/null
python3 "$BASE/batch1114_clinvar_ndd_gene_review_20261027.py" --clinvar-vcf "$BASE/clinvar_reference/$NAME" "$@"

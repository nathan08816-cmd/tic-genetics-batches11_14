#!/usr/bin/env bash
# Single command after lab-specific reference paths and keys have been set.
# Reads existing cohort data. Creates only new outputs, never overwrites old analyses.
set -euo pipefail
PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT}"
SUB="$PROJECT/filtering/family_batches11_14"
HERE="$(cd "$(dirname "$0")" && pwd)"
PACKAGE="$PROJECT/JointCall_Configured_Local_gnomAD_20261110"

# Verified paths from the recorded lab reference configuration.
ANNOTATION_ROOT="${ANNOTATION_ROOT:?Set ANNOTATION_ROOT}"
: "${GNOMAD_ECHTVAR_ARCHIVE:=$ANNOTATION_ROOT/resources/gnomad/gnomad.v4.1.joint.calling_regions.echtvar.zip}"
: "${GNOMAD_VCFANNO_TOML:=$ANNOTATION_ROOT/scripts/annotation/vcfanno.toml}"
: "${GNOMAD_FILTER_KEYS:=gnomad_filter}"

# Override any of these paths by exporting the same variable before invoking.
: "${FILTERED_LOF_VCF:=$SUB/lof_joint_20261026/results/batch1114_lof_QCsite_candidates.with_genotypes.vcf.gz}"
: "${MERGED_VARIANTS:=$PACKAGE/all_jointcall_variants_merged.tsv.gz}"
: "${GNOMAD_RESULTS:=$PACKAGE/gnomad_v4_results.tsv}"
: "${FAMILY_EVENTS:=$PACKAGE/all_family_carrier_events.tsv.gz}"
: "${ANNOTATIONS:=$SUB/lof_joint_20261026/results/batch11_style_ClinVar_NDD_20261027/batch1114_ALL_14124_LoF_splicing_review.tsv.gz}"
: "${OUTPUT_DIR:=$SUB/final_jointcall_$(date +%Y%m%d_%H%M%S)}"

if [[ -z "$GNOMAD_ECHTVAR_ARCHIVE" && -z "$GNOMAD_VCFANNO_TOML" ]]; then
  echo 'Missing GNOMAD_ECHTVAR_ARCHIVE and GNOMAD_VCFANNO_TOML. At least one is required.' >&2
  echo 'Read the annotation project documentation, then export the appropriate file paths.' >&2
  exit 2
fi
if [[ "$GNOMAD_FILTER_KEYS" != "gnomad_filter" ]]; then
  echo 'This packaged finalizer requires GNOMAD_FILTER_KEYS=gnomad_filter as documented in the annotation configuration.' >&2
  exit 2
fi
if [[ -z "$GNOMAD_FILTER_KEYS" ]]; then
  echo 'Missing GNOMAD_FILTER_KEYS. Set exact annotated INFO field names from the annotation documentation.' >&2
  exit 2
fi
if [[ -e "$OUTPUT_DIR" ]];then
  echo "Refusing to overwrite existing output directory: $OUTPUT_DIR" >&2
  exit 2
fi
for input in "$FILTERED_LOF_VCF" "$MERGED_VARIANTS" "$GNOMAD_RESULTS" "$FAMILY_EVENTS" "$ANNOTATIONS";do
  [[ -s "$input" ]] || { echo "Missing or empty input: $input" >&2;exit 2; }
done
mkdir -p "$OUTPUT_DIR"
ARGS=(--vcf "$FILTERED_LOF_VCF" --outdir "$OUTPUT_DIR/local_annotation")
if [[ -n "$GNOMAD_ECHTVAR_ARCHIVE" ]];then ARGS+=(--echtvar-archive "$GNOMAD_ECHTVAR_ARCHIVE"); fi
if [[ -n "$GNOMAD_VCFANNO_TOML" ]];then ARGS+=(--vcfanno-config "$GNOMAD_VCFANNO_TOML"); fi
bash "$HERE/annotate_local_gnomad_flags.sh" "${ARGS[@]}"
# Source documentation's joint INFO key is 'gnomad_filter'.
FILTER_ARGS=()
read -r -a keys <<< "$GNOMAD_FILTER_KEYS"
for key in "${keys[@]}";do FILTER_ARGS+=(--filter-key "$key");done
python3 "$HERE/gnomad_flag_evidence_from_vcf.py" \
  --vcf "$OUTPUT_DIR/local_annotation/local_gnomad_annotations.vcf" \
  --output "$OUTPUT_DIR/local_annotation/local_gnomad_flag_evidence.tsv" \
  "${FILTER_ARGS[@]}"

python3 -u "$HERE/historical_audit/one_run_jointcall_finalizer.py" \
  --merged "$MERGED_VARIANTS" --annotations "$ANNOTATIONS" \
  --vcf "$FILTERED_LOF_VCF" --gnomad "$GNOMAD_RESULTS" \
  --family-events "$FAMILY_EVENTS" \
  --local-flags "$OUTPUT_DIR/local_annotation/local_gnomad_flag_evidence.tsv" \
  --outdir "$OUTPUT_DIR/final_analysis"

echo "COMPLETE: $OUTPUT_DIR/final_analysis"
echo 'Inspect METHODS_AND_FAMILY_RESULTS.md and RUN_MANIFEST.json for run records.'

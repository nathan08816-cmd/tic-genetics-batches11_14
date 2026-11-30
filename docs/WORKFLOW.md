# Analysis workflow

The commands below use the original server scripts and recorded input/output locations. Existing output directories are retained; do not overwrite completed runs.

## 1. Site QC and ANNOVAR

```bash
cd "$PROJECT_ROOT"
S=filtering/family_batches11_14/scripts
bash "$S/01_site_qc_and_annovar.sh" qc
ANNOVAR_DIR="$ANNOVAR_DIR" HUMANDB="$HUMANDB" bash "$S/01_site_qc_and_annovar.sh" annotate
```

Inputs: capture-restricted joint VCF and VQSR scores. Retain original Yale PASS and VQSLOD thresholds; split multiallelic records without reference-based left normalization. ANNOVAR uses a synthetic ALT sample for annotation only. Outputs: `lof_joint_20261026/01_vqsr997_950.all_ycga_filters.vcf.gz`, `02_vqsr997_950.originalPASS.vcf.gz`, `03_vqsr997_950.originalPASS.splitALT.vcf.gz`, `04_refgene.hg38_multianno.vcf` and `.txt`.

## 2. LoF, genotype and family screen

```bash
python3 "$S/02_lof_family_screen.py"
```

Select frameshift insertion/deletion, stopgain, stoploss and coding-splicing (exclude ncRNA-splicing-only). Genotype QC: DP ≥ 10, GQ ≥ 20, ALT reads ≥ 4, heterozygote ALT fraction 0.25–0.75, reference ≤ 0.05, homozygous ALT ≥ 0.80. Failed genotypes become no-calls. Nine contamination-proxy samples masked. The LoF genotype VCF and family-screen results are in `lof_joint_20261026/results/`. Pedigree/phenotype and KING evidence support family classification and segregation.

## 3. Local annotation and intermediate audit

```bash
bash JointCall_Configured_Local_gnomAD_20261110/run_final_jointcall_after_local_flags.sh
```

The wrapper runs `annotate_local_gnomad_flags.sh` (echtvar gnomAD v4.1, then vcfanno ClinVar/regions), extracts INFO evidence with `gnomad_flag_evidence_from_vcf.py`, and invokes `one_run_jointcall_finalizer.py`. All 14,124 variants are retained in `ALL_14124_COMPLETE_AUDIT.tsv`, with internal AF, carriers, family evidence and original classifications. This historical audit also uses older API/ANNOVAR frequency fields; its classifications are superseded by Stage 04.

## 4. Final local gnomAD v4.1 filtering

```bash
SOURCE_RUN="$PROJECT_ROOT/filtering/family_batches11_14/final_jointcall_20261110_171610" \
  bash JointCall_LocalV41_Final_20261110/run_local_v41_final.sh
```

Use the intermediate audit, local evidence and original genotype VCF. Require maximum available gnomAD AF < 0.001, positive AN, joint filter PASS and full-cohort internal AF ≤ 0.015. At least one affected carrier required. REVIEW includes unobserved/unmatched gnomAD alleles, missing gnomAD quality filters, and LCR/segdup/non-autosomal cases with no exclusion criterion. EXCLUDE includes no affected carrier, no callable internal AF, internal AF > 0.015, observed gnomAD AF ≥ 0.001 with passing quality, or a failed joint gnomAD quality filter with usable population evidence. Segregation is a supporting tier. Output: 5,067 PASS, 1,324 REVIEW, 7,733 EXCLUDE; 3,829 PASS genes. Detailed outputs and run manifests: see [PATHS.md](PATHS.md).

## 5. ClinVar prioritization

The November 19 extraction was run locally, not on the lab server, using the final audit and family-event table. The same original script is provided here; the following command is an equivalent invocation:

```bash
source config/paths.env
python3 scripts/05_clinvar_priority/filter_clinvar_plp_pass.py \
  --audit "$FINAL_V41_AUDIT" --events "$FAMILY_EVENTS" --outdir "$CLINVAR_OUTDIR"
```

Exact Pathogenic and Likely_pathogenic PASS labels only; combined labels separate. Outputs: `ClinVar_P_or_LP_PASS_Variants.tsv` (331), `ClinVar_P_or_LP_PASS_Genes.tsv` (304). Gene summaries count distinct affected families; carrier observations are variant-person observations. The original extraction splits genes on semicolons; none of the 331 selected variants has comma-separated symbols.

## 6. Trio and historical gene analyses

Original server trio check:

```bash
python3 filtering/family_batches11_14/trio_validation_tools_20261110/validate_five_trios_from_vcf.py \
  --outdir filtering/family_batches11_14/trio_five_read_qc_20261110
```

The public trio copy uses an external private target TSV rather than embedded identifiers. Four of five tested patterns were compatible in the VCF; read-alignment validation is not established. Earlier analyses include NDD overlap, gene recurrence across families, ClinVar disease annotations and de novo triage (stage 07 scripts). The lab-only family classification helper remains at `family_structure/scripts/family_analysis_td_updated_20261009.py`. ToppGene/HumanBase expression analysis was a separate project.

## Scope

The original finalizer and ClinVar selection were reproduced from saved intermediate tables. The public files retain the historical analysis rules, with path/identifier and reporting-only edits. No full upstream rerun or statistical association analysis is claimed.

# Input and output locations


| Variable | Directory |
|---|---|
| `PROJECT_ROOT` | `TS_ANNOVAR_analysis` |
| `SOURCE_DATA_DIR` | `TS_Exome_PhaseIII/WES/VariantCall_Yale/batches11-14` |
| `ANNOTATION_ROOT` | `dukeQuartet_v3` |

The following paths are relative to `$PROJECT_ROOT` unless indicated.

| Input/output | Recorded location |
|---|---|
| Sample QC, KING pairs, unrelated sample list | `$SOURCE_DATA_DIR/sample_qc/{sample_qc.tsv,relatedness_pairs.tsv,unrelated_samples.txt}` |
| VQSR site scores | `$SOURCE_DATA_DIR/filtering/vqsr_only.sites.vcf.gz` |
| Phenotype workbook | `family_structure/inputs/2026-10-14_PhenotypeData&Criteria_Grant_All.xlsx` |
| Family classification | `family_structure/scripts/` and `family_structure/results/` |
| Capture-restricted input | `filtering/family_batches11_14/targets_twist20/exome_calls.twist20.all_filters.vcf.gz` |
| QC/ANNOVAR scripts | `filtering/family_batches11_14/scripts/` |
| QC/ANNOVAR outputs | `filtering/family_batches11_14/lof_joint_20261026/` |
| LoF genotype VCF | `filtering/family_batches11_14/lof_joint_20261026/results/batch1114_lof_QCsite_candidates.with_genotypes.vcf.gz` |
| ANNOVAR/earlier ClinVar/NDD variant table | `filtering/family_batches11_14/lof_joint_20261026/results/batch11_style_ClinVar_NDD_20261027/batch1114_ALL_14124_LoF_splicing_review.tsv.gz` |
| Historical merged variant, API and family-event tables | `JointCall_Configured_Local_gnomAD_20261110/{all_jointcall_variants_merged.tsv.gz,gnomad_v4_results.tsv,all_family_carrier_events.tsv.gz}` |
| Local gnomAD archive | `$ANNOTATION_ROOT/resources/gnomad/gnomad.v4.1.joint.calling_regions.echtvar.zip` |
| vcfanno configuration/helper | `$ANNOTATION_ROOT/scripts/annotation/{vcfanno.toml,vcfanno.lua}` |
| ClinVar / region reference | `$ANNOTATION_ROOT/resources/clinvar/clinvar.chr.vcf.gz`; `$ANNOTATION_ROOT/resources/regions/{gnomad_lcr.hg38.bed.gz,gnomad_segdup.hg38.bed.gz}` |
| Local annotation and original audit scripts | `JointCall_Configured_Local_gnomAD_20261110/` |
| Original audit | `filtering/family_batches11_14/final_jointcall_20261110_171610/final_analysis/ALL_14124_COMPLETE_AUDIT.tsv` |
| Local annotation evidence | `filtering/family_batches11_14/final_jointcall_20261110_171610/local_annotation/local_gnomad_flag_evidence.tsv` |
| Final v4.1 scripts | `JointCall_LocalV41_Final_20261110/` |
| Final v4.1 outputs | `filtering/family_batches11_14/local_v41_final_20261110_174914/` |
| Final audit | `filtering/family_batches11_14/local_v41_final_20261110_174914/ALL_14124_LOCAL_V41_REASSESSED_AUDIT.tsv` |
| Stage 04 PASS variant/gene lists | same directory: `jointcall_candidate_variants_final.tsv`, `jointcall_candidate_genes_final.tsv` |
| Earlier NDD review | `filtering/family_batches11_14/batch11_style_review/` |
| Trio VCF validation | `filtering/family_batches11_14/trio_five_read_qc_20261110/` |
| Stage 05 ClinVar P/LP variant list (331 variants; generated locally) | `filtering/family_batches11_14/clinvar_priority/ClinVar_P_or_LP_PASS_Variants.tsv` |
| Stage 05 ClinVar P/LP gene list (304 genes; generated locally) | `filtering/family_batches11_14/clinvar_priority/ClinVar_P_or_LP_PASS_Genes.tsv` |

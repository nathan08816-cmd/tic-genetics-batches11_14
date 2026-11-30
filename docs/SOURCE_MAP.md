# Original script sources

Original source locations are relative to the project directory unless noted. The duplicate packaged LoF script is identical to the main copy.

| Original server path or source | Repository script |
|---|---|
| `filtering/family_batches11_14/scripts/01_site_qc_and_annovar.sh` | `scripts/01_site_qc/01_site_qc_and_annovar.sh` |
| `filtering/family_batches11_14/scripts/02_lof_family_screen.py` | `scripts/02_lof_and_family/02_lof_family_screen.py` |
| `JointCall_Configured_Local_gnomAD_20261110/annotate_local_gnomad_flags.sh` | `scripts/03_local_annotation/annotate_local_gnomad_flags.sh` |
| `JointCall_Configured_Local_gnomAD_20261110/gnomad_flag_evidence_from_vcf.py` | `scripts/03_local_annotation/gnomad_flag_evidence_from_vcf.py` |
| `JointCall_Configured_Local_gnomAD_20261110/run_final_jointcall_after_local_flags.sh` | `scripts/03_local_annotation/run_final_jointcall_after_local_flags.sh` |
| `JointCall_LocalV41_Final_20261110/refinalize_local_gnomad_v41.py` | `scripts/04_local_v41_filter/refinalize_local_gnomad_v41.py` |
| `JointCall_LocalV41_Final_20261110/run_local_v41_final.sh` | `scripts/04_local_v41_filter/run_local_v41_final.sh` |
| `family_structure/scripts/family_analysis_td_updated_20261009.py` | (lab-only: private family case records) |
| `family_structure/scripts/full_phenotype_family_audit_20261009.py` | `scripts/02_lof_and_family/full_phenotype_family_audit_20261009.py` |
| `filtering/family_batches11_14/batch11_style_review/batch1114_clinvar_ndd_gene_review_20261027.py` | `scripts/07_gene_analysis_historical/batch1114_clinvar_ndd_gene_review_20261027.py` |
| `filtering/family_batches11_14/batch11_style_review/run_batch1114_clinvar_review.sh` | `scripts/07_gene_analysis_historical/run_batch1114_clinvar_review.sh` |
| `filtering/family_batches11_14/trio_validation_tools_20261110/validate_five_trios_from_vcf.py` | `scripts/06_trio_validation/validate_five_trios_from_vcf.py` |
| `JointCall_Configured_Local_gnomAD_20261110/one_run_jointcall_finalizer.py` | `scripts/03_local_annotation/historical_audit/one_run_jointcall_finalizer.py` |
| November 24 archived copy: `archive/legacy_root_20261110_171554/batch1114_denovo_priority.py` | `scripts/07_gene_analysis_historical/batch1114_denovo_priority.py` |
| November 24 archived copy: `archive/legacy_root_20261110_171554/batch1114_full_jointcall_gene_review.py` | `scripts/07_gene_analysis_historical/batch1114_full_jointcall_gene_review.py` |
| November 19 separate analysis package | `scripts/05_clinvar_priority/filter_clinvar_plp_pass.py` |

The two historical gene-review archive paths were not found in the November 29 collection; copies are retained from the November 24 upload. The ClinVar shortlist was generated in the separate analysis package.

Public copies remove personal paths, embedded trio identifiers and email generation, and rename recipient-specific output filenames. The original filter rules are retained (including the original indel splitting and strict ClinVar label selection). The repository entry point and aggregate-count test are convenience additions, not original analysis stages.

The restored finalizer reproduced all 14,124 rows of the saved final audit with no field differences using saved local evidence reconstructed from the audits. The original ClinVar script reproduced both primary TSVs byte-for-byte. This comparison does not repeat upstream calling or annotation.

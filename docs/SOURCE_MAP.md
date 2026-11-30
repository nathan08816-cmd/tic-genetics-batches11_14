# Original script sources

The November 29 collection matched all 14 recorded SHA-256 checksums. The following are original source hashes, before privacy and path changes. The duplicate packaged LoF script has the same hash as the main copy.

| Original server path | Repository script | SHA-256 prefix |
|---|---|---|
| `filtering/family_batches11_14/scripts/01_site_qc_and_annovar.sh` | `scripts/01_site_qc/01_site_qc_and_annovar.sh` | `cd37774d9824e70c` |
| `filtering/family_batches11_14/scripts/02_lof_family_screen.py` | `scripts/02_lof_and_family/02_lof_family_screen.py` | `83778034671f496e` |
| `JointCall_Configured_Local_gnomAD_20261110/annotate_local_gnomad_flags.sh` | `scripts/03_local_annotation/annotate_local_gnomad_flags.sh` | `7c2e51a9ea14c023` |
| `JointCall_Configured_Local_gnomAD_20261110/gnomad_flag_evidence_from_vcf.py` | `scripts/03_local_annotation/gnomad_flag_evidence_from_vcf.py` | `1c97c4c6ad9ed333` |
| `JointCall_Configured_Local_gnomAD_20261110/run_final_jointcall_after_local_flags.sh` | `scripts/03_local_annotation/run_final_jointcall_after_local_flags.sh` | `ec23bc71ab898cfa` |
| `JointCall_LocalV41_Final_20261110/refinalize_local_gnomad_v41.py` | `scripts/04_local_v41_filter/refinalize_local_gnomad_v41.py` | `6ab7a4f6f637deb3` |
| `JointCall_LocalV41_Final_20261110/run_local_v41_final.sh` | `scripts/04_local_v41_filter/run_local_v41_final.sh` | `3401e225967fb0f9` |
| `family_structure/scripts/family_analysis_td_updated_20261009.py` | (lab-only: private family case records) | `50e124716f818b75` |
| `family_structure/scripts/full_phenotype_family_audit_20261009.py` | `scripts/02_lof_and_family/full_phenotype_family_audit_20261009.py` | `ef54f781f1df36bc` |
| `filtering/family_batches11_14/batch11_style_review/batch1114_clinvar_ndd_gene_review_20261027.py` | `scripts/07_gene_analysis_historical/batch1114_clinvar_ndd_gene_review_20261027.py` | `5b67c16d2927cdfa` |
| `filtering/family_batches11_14/batch11_style_review/run_batch1114_clinvar_review.sh` | `scripts/07_gene_analysis_historical/run_batch1114_clinvar_review.sh` | `f9eaaddd6faf80b0` |
| `filtering/family_batches11_14/trio_validation_tools_20261110/validate_five_trios_from_vcf.py` | `scripts/06_trio_validation/validate_five_trios_from_vcf.py` | `e811699e1f39d26e` |
| `JointCall_Configured_Local_gnomAD_20261110/one_run_jointcall_finalizer.py` | `scripts/03_local_annotation/historical_audit/one_run_jointcall_finalizer.py` | `03353a64c9339f9a` |
| November 24 archived copy: `archive/legacy_root_20261110_171554/batch1114_denovo_priority.py` | `scripts/07_gene_analysis_historical/batch1114_denovo_priority.py` | `2616e12485509738` |
| November 24 archived copy: `archive/legacy_root_20261110_171554/batch1114_full_jointcall_gene_review.py` | `scripts/07_gene_analysis_historical/batch1114_full_jointcall_gene_review.py` | `c795ba0424735e2c` |
| November 19 separate analysis package | `scripts/05_clinvar_priority/filter_clinvar_plp_pass.py` | `f0736bb46c2d2672` |

The two historical gene-review archive paths were not found in the November 29 collection; copies are retained from the November 24 upload. The ClinVar shortlist was generated in the separate analysis package.

Public copies remove personal paths, embedded trio identifiers and email generation, and rename recipient-specific output filenames. The original filter rules are retained (including the original indel splitting and strict ClinVar label selection). The repository entry point and aggregate-count test are convenience additions, not original analysis stages.

The restored finalizer reproduced all 14,124 rows of the saved final audit with no field differences using saved local evidence reconstructed from the audits. The original ClinVar script reproduced both primary TSVs byte-for-byte. This comparison does not repeat upstream calling or annotation.

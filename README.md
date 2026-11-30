# TIC Genetics: Batches 11–14 Variant Analysis

Rare predicted loss-of-function (LoF) and coding-splicing variants in joint-called exomes (GRCh38).

## Workflow

| Stage | Script folder | Output |
|---|---|---|
| 01 | `scripts/01_site_qc/` | Site-QC, split-ALT and ANNOVAR VCFs |
| 02 | `scripts/02_lof_and_family/` | LoF variants, genotype QC and family evidence |
| 03 | `scripts/03_local_annotation/` | Local gnomAD/ClinVar annotations and comprehensive intermediate audit |
| 04 | `scripts/04_local_v41_filter/` | Final PASS/REVIEW/EXCLUDE audit and gene/variant tables |
| 05 | `scripts/05_clinvar_priority/` | ClinVar Pathogenic or Likely pathogenic shortlist |
| 06 | `scripts/06_trio_validation/` | Targeted source-VCF genotype checks |
| 07 | `scripts/07_gene_analysis_historical/` | Earlier NDD overlap, recurrence and de novo reviews |

The comprehensive intermediate audit retains all 14,124 variants and their evidence. Stage 04 reclassifies this audit using local gnomAD v4.1 only; older API and ANNOVAR frequency decisions are not final filtering criteria.

## Parameters

- Yale `FILTER=PASS`; Twist target intervals ±20 bp; VQSLOD SNP ≥ −3.4427, indel ≥ 2.4465. Multiallelic records split using `bcftools norm -m -any`.
- ANNOVAR hg38 RefGene: frameshift insertion/deletion, stopgain, stoploss and coding-splicing; exclude ncRNA-splicing-only.
- Genotype DP ≥ 10, GQ ≥ 20, ALT reads ≥ 4; heterozygous ALT fraction 0.25–0.75, reference ≤ 0.05, homozygous ALT ≥ 0.80. Nine contamination-proxy samples masked.
- Internal cohort AF ≤ 0.015; maximum available gnomAD v4.1 AF < 0.001 with `gnomad_AN > 0` and joint `FILTER=PASS`.
- Missing gnomAD evidence, low-complexity/segmental-duplication regions and non-autosomal cases are reviewed; an affected carrier is required. Strict segregation is supporting evidence, not mandatory.
- ClinVar shortlist: exact `Pathogenic` or `Likely_pathogenic` labels among PASS variants; combined labels tracked separately.

## Filter classifications

- **PASS:** At least one affected carrier, callable internal AF ≤ 0.015, observed gnomAD AF < 0.001 with positive AN and joint FILTER=PASS, and no region/ploidy review flag.
- **REVIEW:** No definite exclusion criterion, but gnomAD evidence is absent/unmatched or its quality filter is missing, or the variant is in a low-complexity region, segmental duplication, or non-autosomal chromosome.
- **EXCLUDE:** No affected carrier, no callable internal AF, internal AF > 0.015, gnomAD maximum AF ≥ 0.001 with passing quality, or a non-PASS gnomAD filter with usable population data.

Family review is a separate segregation category and does not itself prevent PASS.

## Results

| Metric | Count |
|---|---:|
| Individuals / families | 1,245 / 659 |
| Affected / unaffected / unknown | 699 / 534 / 12 |
| LoF/coding-splicing variants | 14,124 |
| PASS / REVIEW / EXCLUDE | 5,067 / 1,324 / 7,733 |
| PASS genes | 3,829 |
| ClinVar P/LP PASS variants / genes | 331 / 304 |
| Preliminary de novo-compatible variants supported by VCF | 4 |

[Commands](docs/WORKFLOW.md) · [Server paths](docs/PATHS.md) · [Source map](docs/SOURCE_MAP.md) · [Aggregate results](results/AGGREGATE_COUNTS.tsv)

```bash
cp config/paths.env.example config/paths.env
# Set local base directories; keep config/paths.env private.
bash workflow.sh --check
bash workflow.sh --clinvar
```

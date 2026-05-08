# ClinVar Variant Reclassification Analysis

Analyses whether gnomAD major releases (v3.1 Oct 2020, v4.0 Nov 2023) changed
how quickly Variants of Uncertain Significance (VUS) in ClinVar are reclassified,
and builds a model to predict which VUS will be reclassified within 24 months.

## Setup

```bash
pip install -r requirements.txt
python src/00_setup_environment.py   # creates directories, validates imports
```

## Run the full pipeline

```bash
make all
```

Or step by step:

```bash
make download        # Download ~76 monthly ClinVar VCF files (~40 GB)
make parse           # Parse VCFs → data/interim/*.parquet
make annotate        # Join gnomAD AF/constraint + ClinGen VCEP
make longitudinal    # Build data/processed/variant_panel.parquet
make cohort          # Define VUS cohort → data/processed/vus_cohort.parquet
make person_period   # Expand to data/processed/person_period.parquet
make survival        # Competing-risks analysis → results/tables/
make predict         # 24-month prediction model → results/tables/
make validate        # Benchmark comparison → results/tables/
make figures         # Generate figures → results/figures/
```

## Quick checks

```bash
make test            # Run 62 unit tests
make dry_run         # List ~76 FTP URLs without downloading
make smoke_parse     # Parse 1000 records from Jan-2023 to verify parser
```

## External data

| File | Source | Notes |
|------|--------|-------|
| `data/external/gnomad_v4_af.tsv.gz` | gnomAD v4 | User-provided |
| `data/external/gnomad_v4_constraint.tsv` | gnomAD v4 | Auto-downloaded |
| `data/external/clingen_vcep_genes.tsv` | ClinGen API | Auto-downloaded |

## Project structure

```
src/
├── utils/          # Shared utilities (parser, schema, storage, logging)
├── cohort_definition_helpers.py  # Pure functions for cohort logic
├── person_period_helpers.py      # Pure functions for interval expansion
├── 00_setup_environment.py  → 10_figures.py   # Pipeline scripts
tests/              # 62 unit tests (pytest)
data/               # raw/, interim/, processed/, external/
results/            # tables/, figures/
```

## Key design decisions

- **VCF INFO parsing**: split on `;`, keep values intact (CLNREVSTAT contains commas)
- **CLNSIG parsing**: substring search, specific-before-generic order (from reference ClinVarParser)
- **Germline filter**: `ORIGIN=1` or `ORIGIN=3` in INFO field
- **Variant key**: `CHROM:POS:REF:ALT` — no `chr` prefix, no leading zeros, uppercase alleles
- **FTP**: weekly releases at `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/`

## References

- Favalli et al. (2024) — quarterly reclassification rate benchmark (0.42%/quarter)
- Kobayashi et al. (2024) — 10-year cumulative incidence (7.2%)
- Sharo et al. — downgrade direction proportion (57.7%)
- Invitae cohort — 4.6% over 8.5 years, 78.8% downgrade
- RENOVO — prediction AUC benchmark (0.967)
- Davidson et al. (2022) — Conflicting → VUS-adjacent classification

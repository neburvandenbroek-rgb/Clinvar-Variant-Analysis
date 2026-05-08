# CLAUDE.md — ClinVar Variant Reclassification Analysis

## Project overview

This repository implements a six-phase pipeline to study whether gnomAD major
releases (v3.1, v4.0) changed VUS reclassification rates in ClinVar, and to
predict which VUS will be reclassified within 24 months.

## Commands

```bash
make test            # Run all unit tests (must pass before any script work)
make setup           # Create dirs, validate imports
make dry_run         # Verify FTP access without downloading
make all             # Full pipeline (takes hours)
make smoke_parse     # Quick parser smoke-test on 1000 records
```

## Key invariants (never break these)

1. **Variant key format**: `CHROM:POS:REF:ALT` — no `chr` prefix, no leading
   zeros in POS, uppercase alleles. Enforced in `src/utils/vcf_parser.py:make_variant_key`.

2. **CLNSIG parsing order**: check `Likely_pathogenic` before `Pathogenic`,
   and `Likely_benign` before `Benign`, because the shorter terms are substrings
   of the longer ones. Implemented in `src/utils/clinvar_schema.py:parse_clnsig`.

3. **Germline filter**: skip records where `ORIGIN` ≠ 1 or 3. Implemented in
   `src/utils/vcf_parser.py:parse_vcf_record`.

4. **INFO parsing**: split on `;` only; never re-split values on `,` or `;`.
   CLNREVSTAT values contain commas (e.g. `criteria_provided,_single_submitter`).

5. **Tests must stay green**: `pytest tests/ -v` must pass 62 tests before
   committing any change to the parsing or cohort logic.

## Script execution order

```
00 → setup directories
01 → download VCFs (needs internet + ~40 GB disk)
02 → parse VCFs to parquet
03 → annotate with gnomAD AF/constraint + ClinGen VCEP
04 → build longitudinal panel
05 → define VUS cohort
06 → expand to person-period
07 → survival analysis (competing risks)
08 → prediction model (Random Forest + XGBoost)
09 → benchmark validation
10 → figures
```

Each script checks for its required inputs and fails fast with a clear message
if they are missing.

## File locations

| File | Purpose |
|------|---------|
| `config.yaml` | All paths, URLs, parameters |
| `src/utils/vcf_parser.py` | VCF line parsing, variant key, INFO field |
| `src/utils/clinvar_schema.py` | CLNSIG→state, MC→group, review stars |
| `src/cohort_definition_helpers.py` | Pure cohort logic (no I/O) |
| `src/person_period_helpers.py` | Pure interval expansion (no I/O) |
| `data/processed/variant_panel.parquet` | All variants × all releases |
| `data/processed/vus_cohort.parquet` | VUS cohort with event labels |
| `data/processed/person_period.parquet` | Interval-format dataset for models |
| `results/tables/` | TSV outputs from scripts 07-09 |
| `results/figures/` | PNG + PDF figures from script 10 |

## External data notes

- **gnomAD v4 AF TSV** (`data/external/gnomad_v4_af.tsv.gz`): user-provided.
  Column names auto-detected from aliases in `03_annotate_external.py`.
  Expected columns: chrom/CHROM, pos/POS, ref/REF, alt/ALT, AF/allele_frequency.
- **gnomAD constraint**: auto-downloaded from public GCS URL in config.
- **ClinGen VCEP**: auto-downloaded from ClinGen API; cached as TSV.
- **ClinVar VCFs**: downloaded from `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/`
  via script 01. The weekly directory is listed at runtime using `ftplib.FTP`.

## Reference implementation

`data/external/reference_parser/ClinVarParser-main/` contains the reference
C-based parser this project was informed by. Key lessons incorporated:
- FTP path is `/weekly/` (not `/archive/`)
- Germline filter via `ORIGIN=1`
- CLNSIG parsing order (specific before generic)
- Both `CLNVC` (variant type) and `MC` (molecular consequence) are in INFO

## Branch

All development on: `claude/clinvar-pipeline-plan-7FAId`

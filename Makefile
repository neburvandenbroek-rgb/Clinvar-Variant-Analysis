.PHONY: all setup download parse annotate longitudinal cohort person_period \
        survival predict validate figures test clean

all: download parse annotate longitudinal cohort person_period survival predict validate figures

setup:
	python src/00_setup_environment.py

download:
	python src/01_download_clinvar.py

parse:
	python src/02_parse_vcf.py

annotate:
	python src/03_annotate_external.py

longitudinal:
	python src/04_build_longitudinal.py

cohort:
	python src/05_cohort_definition.py

person_period:
	python src/06_person_period.py

survival:
	python src/07_survival_analysis.py

predict:
	python src/08_prediction_model.py

validate:
	python src/09_validation.py

figures:
	python src/10_figures.py

test:
	python -m pytest tests/ -v

# Dry-run download (verify FTP access without downloading)
dry_run:
	python src/01_download_clinvar.py --dry-run

# Parse a single release as a quick smoke-test
smoke_parse:
	python src/02_parse_vcf.py --release 2023-01 --sample 1000

clean:
	rm -f data/interim/*.parquet
	rm -f data/processed/*.parquet
	rm -f results/tables/*.tsv
	rm -f results/figures/*

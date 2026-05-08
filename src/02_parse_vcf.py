"""
02_parse_vcf.py
Parse each downloaded ClinVar VCF .gz file into a per-release parquet.

Output schema per file: data/interim/clinvar_YYYYMM.parquet
Columns: variant_key, chrom, pos, ref, alt, macro_state, clnsig_raw,
         mc_group, clnvc, review_stars, n_submitters, geneinfo, release_month
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

from src.utils.clinvar_schema import (
    collapse_mc_to_group,
    parse_clnsig,
    parse_molecular_consequence,
    parse_review_stars,
)
from src.utils.logging_utils import get_logger
from src.utils.storage import write_parquet
from src.utils.vcf_parser import stream_vcf_gz

log = get_logger("02_parse_vcf")

INTERIM_DTYPES = {
    "variant_key": "str",
    "chrom": "str",
    "pos": "int32",
    "ref": "str",
    "alt": "str",
    "macro_state": "str",
    "clnsig_raw": "str",
    "mc_group": "str",
    "clnvc": "str",
    "review_stars": "int8",
    "n_submitters": "int16",
    "geneinfo": "str",
    "release_month": "str",
}


def vcf_filename_to_release_month(filename: str) -> str:
    """Extract YYYY-MM from clinvar_YYYYMMDD.vcf.gz filename."""
    m = re.search(r"clinvar_(\d{4})(\d{2})\d{2}\.vcf", filename)
    if not m:
        raise ValueError(f"Cannot parse release month from filename: {filename}")
    return f"{m.group(1)}-{m.group(2)}"


def parse_one_vcf(vcf_path: str, release_month: str,
                  schema_change_month: str = "2024-01",
                  sample: int = 0) -> pd.DataFrame:
    """Parse a single VCF.gz into a DataFrame."""
    records = []
    for i, rec in enumerate(stream_vcf_gz(vcf_path)):
        if sample and i >= sample:
            break
        mc_term = parse_molecular_consequence(rec["mc_raw"])
        records.append({
            "variant_key": rec["variant_key"],
            "chrom": rec["chrom"],
            "pos": rec["pos"],
            "ref": rec["ref"],
            "alt": rec["alt"],
            "macro_state": parse_clnsig(rec["clnsig_raw"], release_month,
                                        schema_change_month),
            "clnsig_raw": rec["clnsig_raw"],
            "mc_group": collapse_mc_to_group(mc_term),
            "clnvc": rec["clnvc"],
            "review_stars": parse_review_stars(rec["clnrevstat_raw"]),
            "n_submitters": min(rec["n_submitters"], 32767),
            "geneinfo": rec["geneinfo"],
            "release_month": release_month,
        })
    return pd.DataFrame(records)


def run_schema_qc(interim_dir: Path, threshold: float = 0.05):
    """Compare Dec-2023 and Jan-2024 parquets; flag suspect variant_keys."""
    dec_path = interim_dir / "clinvar_202312.parquet"
    jan_path = interim_dir / "clinvar_202401.parquet"
    if not dec_path.exists() or not jan_path.exists():
        log.warning("Skipping Jan-2024 schema QC: one or both files missing.")
        return

    dec = pd.read_parquet(dec_path, columns=["variant_key", "macro_state"])
    jan = pd.read_parquet(jan_path, columns=["variant_key", "macro_state"])
    merged = dec.merge(jan, on="variant_key", suffixes=("_dec", "_jan"))
    changed = (merged["macro_state_dec"] != merged["macro_state_jan"])
    rate = changed.mean()
    log.info(f"Jan-2024 schema QC: {rate:.2%} of shared variants changed state")

    if rate > threshold:
        log.warning(
            f"Jan-2024 schema change rate {rate:.2%} > threshold {threshold:.0%}. "
            "Writing suspect keys."
        )
        suspect = merged.loc[changed, "variant_key"]
        out = interim_dir / "jan2024_schema_artifacts.parquet"
        suspect.to_frame().to_parquet(out, index=False)
        log.info(f"Wrote {len(suspect)} suspect keys to {out}")


def main():
    parser = argparse.ArgumentParser(description="Parse ClinVar VCF files to parquet")
    parser.add_argument("--release", default=None,
                        help="Process only this YYYY-MM release")
    parser.add_argument("--sample", type=int, default=0,
                        help="Read only first N records per file (for testing)")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    raw_dir = Path(cfg["paths"]["raw_dir"])
    interim_dir = Path(cfg["paths"]["interim_dir"])
    interim_dir.mkdir(parents=True, exist_ok=True)
    schema_change = cfg["clinvar"]["germline_schema_change"]
    threshold = cfg["clinvar"]["schema_qc_threshold"]

    vcf_files = sorted(raw_dir.glob("clinvar_*.vcf.gz"))
    if not vcf_files:
        log.error(f"No VCF files found in {raw_dir}. Run 01_download_clinvar.py first.")
        sys.exit(1)

    for vcf_path in vcf_files:
        release_month = vcf_filename_to_release_month(vcf_path.name)
        if args.release and release_month != args.release:
            continue

        out_path = interim_dir / f"clinvar_{release_month.replace('-', '')}.parquet"
        if out_path.exists() and not args.sample:
            log.info(f"Already parsed: {out_path.name}")
            continue

        log.info(f"Parsing {vcf_path.name} → {out_path.name}")
        df = parse_one_vcf(str(vcf_path), release_month, schema_change, args.sample)
        log.info(f"  {len(df)} records | state dist: {df['macro_state'].value_counts().to_dict()}")

        if args.sample:
            print(f"\n--- Sample parse: {vcf_path.name} ---")
            print(f"Records: {len(df)}")
            print(df["macro_state"].value_counts().rename("count").to_string())
        else:
            write_parquet(df, str(out_path), schema_dtypes=INTERIM_DTYPES)

    # Run schema QC after all files are parsed (unless sampling)
    if not args.sample and not args.release:
        run_schema_qc(interim_dir, threshold)

    log.info("02_parse_vcf done.")


if __name__ == "__main__":
    main()

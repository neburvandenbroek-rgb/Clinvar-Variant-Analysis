"""
03_annotate_external.py
Annotate unique variants with gnomAD v4 AF/constraint and ClinGen VCEP coverage.

Reads all interim parquets to build the universe of variant_keys, then joins:
  - gnomAD v4 AF (user-provided TSV or downloaded)
  - gnomAD v4 constraint scores (downloaded from public URL)
  - ClinGen VCEP gene list (downloaded from ClinGen API or local TSV)

Output: data/processed/annotations.parquet
"""

import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from src.utils.logging_utils import get_logger
from src.utils.storage import write_parquet

log = get_logger("03_annotate_external")

# Auto-detect column aliases in user-provided gnomAD TSV
AF_COLUMN_ALIASES = ["AF", "allele_frequency", "af", "AF_grpmax_popmax", "AF_grpmax"]
CHROM_ALIASES = ["chrom", "CHROM", "#CHROM", "chromosome"]
POS_ALIASES = ["pos", "POS", "position"]
REF_ALIASES = ["ref", "REF", "reference"]
ALT_ALIASES = ["alt", "ALT", "alternate"]


def detect_column(columns: list, aliases: list, label: str) -> str:
    for alias in aliases:
        if alias in columns:
            return alias
    raise ValueError(
        f"Cannot find {label} column in gnomAD TSV. "
        f"Expected one of: {aliases}. Found: {columns}"
    )


def collect_unique_variants(interim_dir: Path) -> pd.DataFrame:
    """Read all interim parquets and return deduplicated variant metadata."""
    frames = []
    for p in sorted(interim_dir.glob("clinvar_*.parquet")):
        df = pd.read_parquet(p, columns=["variant_key", "chrom", "pos", "ref", "alt",
                                          "geneinfo"])
        frames.append(df)
    if not frames:
        log.error(f"No interim parquets in {interim_dir}")
        sys.exit(1)
    all_variants = pd.concat(frames, ignore_index=True)
    uniq = all_variants.drop_duplicates("variant_key")
    log.info(f"Unique variants to annotate: {len(uniq):,}")
    return uniq


def load_gnomad_af(tsv_path: str, variants_df: pd.DataFrame) -> pd.DataFrame:
    """Join gnomAD v4 AF onto variants. Returns variants_df with gnomad_af column."""
    if not Path(tsv_path).exists():
        log.warning(f"gnomAD AF file not found: {tsv_path}. AF will be NaN.")
        variants_df["gnomad_af"] = np.nan
        variants_df["gnomad_af_log"] = np.nan
        return variants_df

    log.info(f"Loading gnomAD AF from {tsv_path}")
    gnomad = pd.read_csv(tsv_path, sep="\t", low_memory=False)
    cols = list(gnomad.columns)

    chrom_col = detect_column(cols, CHROM_ALIASES, "chrom")
    pos_col = detect_column(cols, POS_ALIASES, "pos")
    ref_col = detect_column(cols, REF_ALIASES, "ref")
    alt_col = detect_column(cols, ALT_ALIASES, "alt")
    af_col = detect_column(cols, AF_COLUMN_ALIASES, "AF")

    gnomad["variant_key"] = (
        gnomad[chrom_col].astype(str).str.replace(r"^chr", "", regex=True) + ":" +
        gnomad[pos_col].astype(str) + ":" +
        gnomad[ref_col].astype(str).str.upper() + ":" +
        gnomad[alt_col].astype(str).str.upper()
    )
    gnomad = gnomad[["variant_key", af_col]].rename(columns={af_col: "gnomad_af"})
    gnomad["gnomad_af"] = pd.to_numeric(gnomad["gnomad_af"], errors="coerce")

    merged = variants_df.merge(gnomad, on="variant_key", how="left")
    merged["gnomad_af_log"] = np.log10(merged["gnomad_af"].clip(lower=1e-9))
    log.info(f"  gnomAD AF coverage: {merged['gnomad_af'].notna().mean():.1%}")
    return merged


def load_gnomad_constraint(constraint_path: str, constraint_url: str,
                            variants_df: pd.DataFrame) -> pd.DataFrame:
    """Join gnomAD v4 constraint scores (pLI, LOEUF) by gene symbol."""
    if not Path(constraint_path).exists():
        log.info(f"Downloading gnomAD constraint from {constraint_url}")
        try:
            urllib.request.urlretrieve(constraint_url, constraint_path)
        except Exception as e:
            log.warning(f"Could not download gnomAD constraint: {e}. Scores will be NaN.")
            variants_df["pli_score"] = np.nan
            variants_df["loeuf_score"] = np.nan
            return variants_df

    log.info(f"Loading gnomAD constraint from {constraint_path}")
    constraint = pd.read_csv(constraint_path, sep="\t", low_memory=False)

    gene_col = next((c for c in ["gene", "gene_id", "gene_symbol"] if c in constraint.columns), None)
    pli_col = next((c for c in ["pLI", "pli"] if c in constraint.columns), None)
    loeuf_col = next((c for c in ["oe_lof_upper", "loeuf", "LOEUF"] if c in constraint.columns), None)

    if gene_col is None:
        log.warning("No gene column found in constraint file. Scores will be NaN.")
        variants_df["pli_score"] = np.nan
        variants_df["loeuf_score"] = np.nan
        return variants_df

    keep = [gene_col]
    rename = {gene_col: "gene_symbol"}
    if pli_col:
        keep.append(pli_col)
        rename[pli_col] = "pli_score"
    if loeuf_col:
        keep.append(loeuf_col)
        rename[loeuf_col] = "loeuf_score"

    constraint = constraint[keep].rename(columns=rename)
    constraint = constraint.drop_duplicates("gene_symbol")

    # Extract primary gene symbol from GENEINFO (format: SYMBOL:ID)
    variants_df["gene_symbol"] = variants_df["geneinfo"].str.split(":").str[0]
    merged = variants_df.merge(constraint, on="gene_symbol", how="left")

    for col in ["pli_score", "loeuf_score"]:
        if col not in merged.columns:
            merged[col] = np.nan

    log.info(f"  Constraint coverage: {merged['pli_score'].notna().mean():.1%}")
    return merged


def load_vcep_genes(vcep_local: str, vcep_url: str) -> set:
    """Return a set of gene symbols covered by a ClinGen VCEP."""
    if Path(vcep_local).exists():
        log.info(f"Loading VCEP list from {vcep_local}")
        df = pd.read_csv(vcep_local, sep="\t")
        col = next((c for c in ["gene_symbol", "gene", "Gene"] if c in df.columns), df.columns[0])
        return set(df[col].dropna().str.strip())

    log.info(f"Downloading VCEP list from {vcep_url}")
    try:
        with urllib.request.urlopen(vcep_url, timeout=20) as resp:
            data = json.loads(resp.read())
        genes = set()
        for item in data.get("affiliations", data if isinstance(data, list) else []):
            g = item.get("gene_symbol") or item.get("gene")
            if g:
                genes.add(str(g).strip())
        log.info(f"  Loaded {len(genes)} VCEP-covered genes")

        # Cache locally
        Path(vcep_local).parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"gene_symbol": sorted(genes)}).to_csv(vcep_local, sep="\t", index=False)
        return genes
    except Exception as e:
        log.warning(f"Could not load VCEP list: {e}. vcep_covered will be False.")
        return set()


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Annotate variants with external data")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    interim_dir = Path(cfg["paths"]["interim_dir"])
    processed_dir = Path(cfg["paths"]["processed_dir"])
    processed_dir.mkdir(parents=True, exist_ok=True)

    out_path = processed_dir / "annotations.parquet"

    variants = collect_unique_variants(interim_dir)

    # gnomAD AF
    variants = load_gnomad_af(cfg["gnomad"]["v4_local"], variants)

    # gnomAD constraint
    variants = load_gnomad_constraint(
        cfg["gnomad"]["constraint_local"],
        cfg["gnomad"]["constraint_url"],
        variants,
    )

    # ClinGen VCEP
    vcep_genes = load_vcep_genes(cfg["clingen"]["vcep_local"],
                                  cfg["clingen"]["vcep_url"])
    if "gene_symbol" not in variants.columns:
        variants["gene_symbol"] = variants["geneinfo"].str.split(":").str[0]
    variants["vcep_covered"] = variants["gene_symbol"].isin(vcep_genes)

    log.info(f"  VCEP coverage: {variants['vcep_covered'].mean():.1%}")

    # Write output
    out_cols = ["variant_key", "gnomad_af", "gnomad_af_log",
                "pli_score", "loeuf_score", "vcep_covered"]
    for col in out_cols:
        if col not in variants.columns:
            variants[col] = np.nan if col != "vcep_covered" else False

    write_parquet(
        variants[out_cols],
        str(out_path),
        schema_dtypes={"gnomad_af": "float32", "gnomad_af_log": "float32",
                       "pli_score": "float32", "loeuf_score": "float32",
                       "vcep_covered": "bool"},
    )
    log.info(f"Wrote {len(variants):,} rows to {out_path}")


if __name__ == "__main__":
    main()

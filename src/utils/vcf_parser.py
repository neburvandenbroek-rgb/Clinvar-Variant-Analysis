"""
ClinVar VCF parsing utilities.

Confirmed VCF INFO field structure (from reference filter.md):
  ALLELEID=..;CLNDISDB=..;CLNDN=..;CLNHGVS=..;
  CLNREVSTAT=criteria_provided,_single_submitter;
  CLNSIG=Benign;CLNVC=single_nucleotide_variant;CLNVCSO=SO:0001483;
  GENEINFO=ISG15:9636;MC=SO:0001583|missense_variant;ORIGIN=1;RS=..

Germline filter: ORIGIN=1 (somatic = 2, germline+somatic = 3).
Parsing strategy: split INFO on ';', then split each token on '=' once.
Values may themselves contain commas (e.g. CLNREVSTAT) — never re-split on ','.
"""

import gzip
import re
from typing import Iterator, Optional


# ---------------------------------------------------------------------------
# Variant key normalisation
# ---------------------------------------------------------------------------

def make_variant_key(chrom: str, pos: str, ref: str, alt: str) -> str:
    """Return 'CHROM:POS:REF:ALT' in canonical form.

    - Strip 'chr' / 'Chr' prefix from chrom
    - Strip leading zeros from POS
    - Uppercase REF and ALT
    """
    chrom = re.sub(r"^[Cc]hr", "", chrom.strip())
    pos_str = str(int(pos))  # removes leading zeros via int conversion
    return f"{chrom}:{pos_str}:{ref.strip().upper()}:{alt.strip().upper()}"


# ---------------------------------------------------------------------------
# INFO field parsing
# ---------------------------------------------------------------------------

def parse_info_field(info_str: str) -> dict:
    """Parse a VCF INFO string into a dict.

    Split on ';' to get key=value tokens; split each on '=' only once so that
    values containing '=' (rare) are preserved.  Flag-only keys (no '=') map
    to True.
    """
    result = {}
    for token in info_str.split(";"):
        token = token.strip()
        if not token:
            continue
        if "=" in token:
            key, value = token.split("=", 1)
            result[key] = value
        else:
            result[token] = True
    return result


# ---------------------------------------------------------------------------
# Single-record parsing
# ---------------------------------------------------------------------------

def parse_vcf_record(line: str) -> Optional[dict]:
    """Parse one VCF data line.

    Returns a dict with keys:
        variant_key, chrom, pos, ref, alt,
        clnsig_raw, clnrevstat_raw, mc_raw, clnvc, geneinfo,
        n_submitters, origin
    or None when the record should be skipped.

    Skip conditions:
    - Header line (starts with '#')
    - Fewer than 8 tab-separated columns
    - ALT contains ',' (multi-allelic site)
    - CLNSIG absent from INFO
    - ORIGIN present and not '1' (non-germline)
    """
    if not line or line.startswith("#"):
        return None

    cols = line.rstrip("\n").split("\t")
    if len(cols) < 8:
        return None

    chrom, pos, vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
    info_str = cols[7]

    # Skip multi-allelic sites
    if "," in alt:
        return None

    info = parse_info_field(info_str)

    clnsig_raw = info.get("CLNSIG", "")
    if not clnsig_raw:
        return None

    # Germline filter via ORIGIN field
    origin = info.get("ORIGIN", "1")  # assume germline when field absent
    if origin not in ("1", "3"):  # 1=germline, 3=germline+somatic
        return None

    # Count submitters from CLNDISDB or fall back to CLNACCVER or CLNSIGCONF
    # Simplest proxy: number of '|'-separated entries in CLNSIGSCV if present
    clnsigscv = info.get("CLNSIGSCV", "")
    n_submitters = len(clnsigscv.split("|")) if clnsigscv else 1

    return {
        "variant_key": make_variant_key(chrom, pos, ref, alt),
        "chrom": re.sub(r"^[Cc]hr", "", chrom.strip()),
        "pos": int(pos),
        "ref": ref.strip().upper(),
        "alt": alt.strip().upper(),
        "clnsig_raw": clnsig_raw,
        "clnrevstat_raw": info.get("CLNREVSTAT", ""),
        "mc_raw": info.get("MC", ""),
        "clnvc": info.get("CLNVC", ""),
        "geneinfo": info.get("GENEINFO", ""),
        "n_submitters": n_submitters,
        "origin": origin,
    }


# ---------------------------------------------------------------------------
# File streaming
# ---------------------------------------------------------------------------

def stream_vcf_gz(filepath: str) -> Iterator[dict]:
    """Yield parsed dicts for each germline variant record in a .vcf.gz file."""
    opener = gzip.open if filepath.endswith(".gz") else open
    with opener(filepath, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            record = parse_vcf_record(line)
            if record is not None:
                yield record

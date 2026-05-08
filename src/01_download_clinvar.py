"""
01_download_clinvar.py
Download monthly ClinVar VCF files from NCBI FTP.

FTP base confirmed: ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/
Files are released weekly; we pick the last release within each calendar month.
"""

import argparse
import ftplib
import os
import sys
from pathlib import Path

import requests
import yaml
from tqdm import tqdm

from src.utils.logging_utils import get_logger

log = get_logger("01_download")


def load_config(path: str = "config.yaml") -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def list_ftp_files(host: str, ftp_dir: str) -> list:
    """Return sorted list of (filename, size) tuples from an FTP directory."""
    log.info(f"Connecting to FTP {host}{ftp_dir}")
    ftp = ftplib.FTP(host, timeout=30)
    ftp.login()
    entries = []
    ftp.cwd(ftp_dir)
    ftp.retrlines("LIST", entries.append)
    ftp.quit()

    files = []
    for entry in entries:
        parts = entry.split()
        if len(parts) < 9:
            continue
        name = parts[-1]
        try:
            size = int(parts[4])
        except (ValueError, IndexError):
            size = 0
        files.append((name, size))
    return sorted(files)


def build_month_file_map(files: list, filename_pattern: str) -> dict:
    """Map YYYY-MM → filename, choosing the last weekly release per month.

    Only includes files matching 'clinvar_YYYYMMDD.vcf.gz'.
    """
    import re
    month_map = {}
    pat = re.compile(r"clinvar_(\d{4})(\d{2})(\d{2})\.vcf\.gz$")
    for name, _ in files:
        m = pat.match(name)
        if not m:
            continue
        year, month, day = m.group(1), m.group(2), m.group(3)
        key = f"{year}-{month}"
        # Keep the latest day within each month
        if key not in month_map or name > month_map[key]:
            month_map[key] = name
    return month_map


def download_file(url: str, dest: str) -> bool:
    """Download url to dest, showing a tqdm progress bar. Returns True on success."""
    try:
        r = requests.get(url, stream=True, timeout=60)
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        with open(dest, "wb") as f, tqdm(
            total=total, unit="B", unit_scale=True,
            desc=os.path.basename(dest), leave=False
        ) as pbar:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)
                pbar.update(len(chunk))
        return True
    except Exception as e:
        log.error(f"Failed to download {url}: {e}")
        if os.path.exists(dest):
            os.remove(dest)
        return False


def main():
    parser = argparse.ArgumentParser(description="Download ClinVar VCF files")
    parser.add_argument("--dry-run", action="store_true",
                        help="List files without downloading")
    parser.add_argument("--start", default=None,
                        help="Start YYYY-MM (overrides config)")
    parser.add_argument("--end", default=None,
                        help="End YYYY-MM (overrides config)")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    cfg = load_config(args.config)
    ftp_cfg = cfg["ftp"]
    host = ftp_cfg["host"]
    ftp_dir = ftp_cfg["base_path"].rstrip("/") + "/" + ftp_cfg["archive_subdir"].strip("/")

    start_ym = (args.start or ftp_cfg["start_date"])[:7]
    end_ym = (args.end or ftp_cfg["end_date"])[:7]
    raw_dir = Path(cfg["paths"]["raw_dir"])
    raw_dir.mkdir(parents=True, exist_ok=True)

    # Build HTTPS base URL (NCBI FTP is accessible via HTTPS)
    https_base = f"https://{host}{ftp_cfg['base_path']}{ftp_cfg['archive_subdir']}"

    log.info("Listing FTP directory to build month→file map...")
    files = list_ftp_files(host, "/" + ftp_dir.lstrip("/"))
    month_map = build_month_file_map(files, ftp_cfg["filename_pattern"])

    # Filter to requested date range
    selected = {k: v for k, v in month_map.items() if start_ym <= k <= end_ym}

    log.info(f"Found {len(selected)} monthly releases between {start_ym} and {end_ym}")

    if args.dry_run:
        for month in sorted(selected):
            print(f"{month}  {https_base}{selected[month]}")
        return

    ok, failed = 0, 0
    for month in sorted(selected):
        filename = selected[month]
        dest = raw_dir / filename
        url = https_base + filename
        if dest.exists():
            log.info(f"Already downloaded: {filename}")
            ok += 1
            continue
        log.info(f"Downloading {filename}...")
        if download_file(url, str(dest)):
            ok += 1
        else:
            failed += 1

    log.info(f"Done. Downloaded: {ok}, Failed: {failed}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()

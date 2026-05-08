"""
00_setup_environment.py
Create all required directory structure and verify required packages are importable.
"""

import importlib
import sys
from pathlib import Path

import yaml

REQUIRED_PACKAGES = [
    "pandas", "pyarrow", "requests", "tqdm",
    "sklearn", "xgboost", "shap", "statsmodels",
    "matplotlib", "seaborn", "scipy", "yaml",
]

DIRS = [
    "data/raw", "data/interim", "data/processed",
    "data/external", "data/logs",
    "results/tables", "results/figures",
]


def setup():
    # Load config to validate it parses correctly
    config_path = Path("config.yaml")
    if not config_path.exists():
        print("ERROR: config.yaml not found", file=sys.stderr)
        sys.exit(1)
    with open(config_path) as f:
        yaml.safe_load(f)

    # Create directories
    for d in DIRS:
        Path(d).mkdir(parents=True, exist_ok=True)

    # Validate imports
    missing = []
    for pkg in REQUIRED_PACKAGES:
        try:
            importlib.import_module(pkg)
        except ImportError:
            missing.append(pkg)

    if missing:
        print(f"ERROR: missing packages: {', '.join(missing)}", file=sys.stderr)
        print("Run: pip install -r requirements.txt", file=sys.stderr)
        sys.exit(1)

    print("Environment OK")


if __name__ == "__main__":
    setup()

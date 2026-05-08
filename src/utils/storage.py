import os
from pathlib import Path
from typing import Optional

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq


def write_parquet(df: pd.DataFrame, path: str,
                  schema_dtypes: Optional[dict] = None) -> None:
    """Cast dtypes then write parquet, creating parent directories as needed."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    if schema_dtypes:
        for col, dtype in schema_dtypes.items():
            if col in df.columns:
                df = df.astype({col: dtype})
    df.to_parquet(path, index=False, engine="pyarrow")


def read_parquet(path: str, columns: Optional[list] = None,
                 filters=None) -> pd.DataFrame:
    """Read parquet with optional column selection and pushdown filters."""
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"Required file not found: {path}\n"
            "Run the prerequisite script to generate it."
        )
    return pd.read_parquet(path, columns=columns, filters=filters, engine="pyarrow")

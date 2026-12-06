"""Lossless access to extracted qPCR workbooks."""
from pathlib import Path
import pandas as pd


def iter_workbooks(root: str | Path):
    """Yield workbook paths in deterministic order."""
    return iter(sorted(Path(root).rglob("*.xlsx")))


def read_sheet(path: str | Path, sheet: str = "Results", **kwargs):
    """Read an instrument worksheet; use header=None to inspect raw rows."""
    return pd.read_excel(path, sheet_name=sheet, **kwargs)

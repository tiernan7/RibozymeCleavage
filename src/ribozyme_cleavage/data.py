"""Access CPEB3 measurement tables and instrument workbooks."""
from pathlib import Path
import pandas as pd


def iter_workbooks(root: str | Path):
    """Yield XLS and XLSX paths in deterministic order."""
    return iter(sorted(p for p in Path(root).rglob("*") if p.is_file() and p.suffix.lower() in {".xls", ".xlsx"}))


def read_sheet(path: str | Path, sheet: str = "Results", **kwargs):
    """Read an instrument worksheet; use header=None to inspect raw rows."""
    return pd.read_excel(path, sheet_name=sheet, **kwargs)


def load_well_results(data_root: str | Path = "data"):
    """Load the original compiled well-level CSV (not inferred cleavage labels)."""
    return pd.read_csv(Path(data_root) / "processed/schaffter_cpeb3/Schaffter_CPEB3_qPCR_well_results.csv")

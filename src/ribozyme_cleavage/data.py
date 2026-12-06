
"""Loading and preprocessing CPEB3 experimental measurements."""

from pathlib import Path

import numpy as np
import pandas as pd


DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


# ---------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------

def iter_workbooks(root: str | Path = DATA_ROOT):
    """Yield XLS and XLSX paths in deterministic order."""
    return iter(sorted(
        p for p in Path(root).rglob("*")
        if p.is_file() and p.suffix.lower() in {".xls", ".xlsx"}
    ))


def read_sheet(path: str | Path, sheet: str = "Results", **kwargs):
    """Read an instrument worksheet."""
    return pd.read_excel(path, sheet_name=sheet, **kwargs)


def load_well_results(data_root: str | Path = DATA_ROOT):
    """Load compiled well-level qPCR measurements."""
    return pd.read_csv(
        Path(data_root)
        / "processed/schaffter_cpeb3"
        / "Schaffter_CPEB3_qPCR_well_results.csv"
    )


def iter_csvs(root: str | Path = DATA_ROOT):
    """Yield available CSV files."""
    return iter(sorted(Path(root).rglob("*.csv")))


# ---------------------------------------------------------------------
# Data inspection and selection
# ---------------------------------------------------------------------

def inspect_columns(df: pd.DataFrame):
    """Summarize columns, types, missingness and unique values."""
    return pd.DataFrame({
        "dtype": df.dtypes,
        "missing": df.isna().sum(),
        "unique": df.nunique(),
    })


def filter_data(df: pd.DataFrame, **conditions):
    """Filter measurements by column values."""
    mask = pd.Series(True, index=df.index)

    for column, value in conditions.items():
        if isinstance(value, (list, tuple, set, np.ndarray)):
            mask &= df[column].isin(value)
        else:
            mask &= df[column].eq(value)

    return df.loc[mask].copy()


def summarize_groups(df: pd.DataFrame, group_by):
    """Count observations within experimental groups."""
    return (
        df.groupby(group_by, dropna=False)
        .size()
        .reset_index(name="n")
    )


# ---------------------------------------------------------------------
# Experimental statistics
# ---------------------------------------------------------------------

def aggregate_replicates(
    df: pd.DataFrame,
    group_by,
    value_col: str,
):
    """Calculate group-level descriptive statistics."""
    return (
        df.groupby(group_by, dropna=False)[value_col]
        .agg(
            mean="mean",
            std="std",
            sem="sem",
            n="count",
        )
        .reset_index()
    )


# ---------------------------------------------------------------------
# Training data preparation
# ---------------------------------------------------------------------

def build_training_arrays(
    df: pd.DataFrame,
    feature_cols,
    target_col: str,
):
    """Convert a prepared dataset into feature and target arrays."""
    X = df[feature_cols].to_numpy(dtype=np.float32)
    y = df[target_col].to_numpy(dtype=np.float32)

    if not np.isfinite(X).all() or not np.isfinite(y).all():
        raise ValueError("Features or targets contain nonfinite values.")

    return X, y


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


# CPEB3-specific measurement processing

def standardize_qpcr(df: pd.DataFrame) -> pd.DataFrame:
    """Copy measurements and normalize Ct and primer labels."""
    qpcr = df.copy()
    qpcr['ct'] = pd.to_numeric(qpcr['CT'], errors='coerce')
    qpcr['primer'] = (qpcr['Target Name'].str.replace(r'-rep\d+$', '', regex=True)
                      .str.replace('F3-R5h', 'F3R5h', regex=False))
    return qpcr


def calibration_standards(df: pd.DataFrame) -> pd.DataFrame:
    """Return nominal U dilution series, retaining original sample labels."""
    qpcr = standardize_qpcr(df)
    standards = qpcr.loc[qpcr['Sample Name'].str.match(r'^U[^-]*-\d+$', na=False) & (qpcr['Omit'] == 0)].copy()
    standards['dilution'] = standards['Sample Name'].str.extract(r'-(\d+)$')[0].astype(float)
    standards['series'] = standards['Sample Name'].str.split('-').str[0]
    return standards


def estimate_cleavage_fractions(df: pd.DataFrame) -> pd.DataFrame:
    """Estimate fractions per run by delta-delta Ct; propagate technical SD, not SEM.

    Primer assignments and undiluted U/G labels follow the validated notebook.
    Fractions are not clipped; out-of-range estimates should be investigated.
    """
    qpcr = standardize_qpcr(df)
    qpcr["primer"] = qpcr["primer"].map({
        "F3R5h": "intact",
        "F2hR": "reference",
    })

    # Select undiluted active and inactive RNA samples
    samples = qpcr[
        qpcr["Sample Name"].str.match(r"^[UG][^-]*-100$")
        & (qpcr["Omit"] == 0)
    ].copy()

    samples["sample"] = samples["Sample Name"].str[0]

    group_cols = [
        "figure",
        "construct",
        "workbook_replicate",
    ]

    results = []

    for keys, group in samples.groupby(group_cols):

        stats = (
            group.groupby(["sample", "primer"])["ct"]
            .agg(["mean", "std", "count"])
        )

        if len(stats) != 4 or not (stats['count'] == 3).all():
            raise ValueError(f'Expected four groups of three valid Ct wells: {keys}')

        # Mean Ct differences
        delta_ct_G = (
            stats.loc[("G", "intact"), "mean"]
            - stats.loc[("G", "reference"), "mean"]
        )

        delta_ct_U = (
            stats.loc[("U", "intact"), "mean"]
            - stats.loc[("U", "reference"), "mean"]
        )

        delta_delta_ct = delta_ct_G - delta_ct_U

        # Fraction intact and cleaved
        f_intact = 2 ** (-delta_delta_ct)
        f_cleaved = 1 - f_intact

        # Propagate technical replicate uncertainty
        sigma_ddct = np.sqrt(
            np.sum(stats["std"] ** 2)
        )

        sigma_fraction = (
            np.log(2) * f_intact * sigma_ddct
        )

        results.append({
            **dict(zip(group_cols, keys)),
            "delta_ct_G": delta_ct_G,
            "delta_ct_U": delta_ct_U,
            "delta_delta_ct": delta_delta_ct,
            "sigma_ddct": sigma_ddct,
            "fraction_intact": f_intact,
            "fraction_cleaved": f_cleaved,
            "sigma_fraction": sigma_fraction,
        })

    return pd.DataFrame(results)


def load_construct_sequences(data_root: str | Path = DATA_ROOT) -> pd.DataFrame:
    """Load verified full active RNA transcripts; reject missing or invalid records."""
    path = Path(data_root) / 'sequences' / 'cpeb3_constructs.csv'
    table = pd.read_csv(path, dtype=str)
    required = {'construct', 'sequence', 'source'}
    if not required.issubset(table.columns) or table.empty:
        raise ValueError('No verified construct sequences available; consult data/sequences/README.md')
    if table['construct'].duplicated().any() or not table['sequence'].str.fullmatch('[ACGU]+').fillna(False).all() or not table['source'].fillna('').str.strip().ne('').all():
        raise ValueError('Invalid or duplicate sequence records')
    return table


def attach_construct_sequences(targets: pd.DataFrame, data_root: str | Path = DATA_ROOT) -> pd.DataFrame:
    """Join run-level targets to verified construct sequences without silent loss."""
    joined = targets.merge(load_construct_sequences(data_root), on='construct', how='left', validate='many_to_one')
    if joined['sequence'].isna().any():
        raise ValueError('Missing verified sequence for one or more target constructs')
    return joined

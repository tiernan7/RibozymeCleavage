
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

# Full-study processing using the authors' explicit plate map.
FULL_ROOT = DATA_ROOT / "raw/schaffter_full/extracted"
STUDY_SHEETS = {"3A": "Figure 3 Ro", "3C": "Figure 3 Rh", "4B": "Figure 4"}

def load_study_plate_map(figure: str, root: str | Path = FULL_ROOT):
    """Read the original experiment manifest; no inferred primer names."""
    return pd.read_excel(Path(root) / "list_experiments_paths_final.xlsx",
                         sheet_name=STUDY_SHEETS[figure])


def estimate_study_cleavage(figure: str, root: str | Path = FULL_ROOT):
    """Reproduce the authors' ideal-PCR estimator with population technical SD.

    Reference: RT_qPCR_Rz_analysis_ave3.py, tech_rep_ave=1 branch.
    Uses explicit well coordinates instead of assuming spreadsheet row order.
    """
    root = Path(root)
    rows = []
    for _, exp in load_study_plate_map(figure, root).iterrows():
        path = root / str(exp["folder_path"]).replace(chr(92), "/") / str(exp["file_name"])
        wells = pd.read_excel(path, sheet_name="Results", skiprows=35)
        if wells["Well Position"].dropna().duplicated().any():
            raise ValueError(f"Duplicate well positions: {path}")
        ct = pd.to_numeric(wells.set_index("Well Position")["CT"], errors="coerce")
        ref = str(exp["ref_well"]).split()
        intact = str(exp["ref_well_u"]).split()
        if len(ref) != 3 or len(intact) != 3 or int(exp["primers"]) != 2:
            raise ValueError(f"Unexpected plate layout: {path}")
        gpos = int(exp["G_pos"])
        first_col = int(ref[0][1:])
        def values(positions, offset):
            names = [p[0] + str(first_col + offset) for p in positions]
            out = ct.reindex(names).to_numpy(dtype=float)
            if not np.isfinite(out).all():
                raise ValueError(f"Missing or invalid Ct: {path}, {names}")
            return out
        uo, go = values(ref, 0), values(ref, gpos - 1)
        uu, gu = values(intact, 0), values(intact, gpos - 1)
        delta_g = gu.mean() - go.mean()
        delta_u = uu.mean() - uo.mean()
        ddct = delta_g - delta_u
        frac = 2.0 ** (-ddct)
        # Authors use np.std (ddof=0), unlike the earlier sample-SD implementation.
        sigma = np.sqrt(sum(np.var(v, ddof=0) for v in (uo, go, uu, gu)))
        rows.append(dict(figure=figure, construct=str(exp["Gate"]).replace("*", ""),
                         workbook_replicate=int(exp["bio_rep"]), source_workbook=path.name,
                         delta_ct_G=delta_g, delta_ct_U=delta_u, delta_delta_ct=ddct,
                         sigma_ddct=sigma, fraction_intact=frac,
                         fraction_cleaved=1-frac, sigma_fraction=np.log(2)*frac*sigma))
    return pd.DataFrame(rows).sort_values(["construct", "workbook_replicate"]).reset_index(drop=True)


def load_primary_ivt_targets(root: str | Path = FULL_ROOT):
    """Return all Figure 3A/3C runs; cellular measurements remain separate."""
    result = pd.concat([estimate_study_cleavage(f, root) for f in ("3A", "3C")], ignore_index=True)
    if len(result) != 16 or result["construct"].nunique() != 8:
        raise ValueError("Expected 16 runs for eight primary IVT constructs")
    return result


def load_plasmid_sequences(data_root: str | Path = DATA_ROOT):
    """Load explicitly labeled pre-terminator insert proxies."""
    table = pd.read_csv(Path(data_root) / "sequences/plasmid_constructs.csv")
    if (table["construct"].duplicated().any()
            or not table["sequence"].str.fullmatch("[ACGU]{149}").fillna(False).all()
            or not table["sequence_kind"].eq("plasmid_insert_proxy").all()):
        raise ValueError("Invalid plasmid insert records")
    return table


def attach_plasmid_sequences(targets: pd.DataFrame, data_root: str | Path = DATA_ROOT):
    """Return matched targets and unmatched targets separately, never silently drop runs."""
    joined = targets.merge(load_plasmid_sequences(data_root), on="construct",
                           how="left", validate="many_to_one")
    missing = joined["sequence"].isna()
    return joined.loc[~missing].copy(), joined.loc[missing].copy()

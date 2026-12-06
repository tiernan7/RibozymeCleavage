
"""mRNABench interface for RNA representation analysis."""

from pathlib import Path
from typing import Callable

import torch
import pandas as pd
import mrna_bench as mb

from mrna_bench.embedder import DatasetEmbedder


def configure_storage(root: str = ".local/mrnabench"):
    """Configure local dataset and model weight storage."""
    root = Path(root).resolve()

    for directory in ("data", "weights"):
        (root / directory).mkdir(parents=True, exist_ok=True)

    mb.update_data_path(str(root / "data"))
    mb.update_model_weights_path(str(root / "weights"))


def load_model(
    model_name: str,
    model_version: str | None = None,
    device: str = "cpu",
    **kwargs,
):
    """Load a pretrained nucleotide foundation model."""
    return mb.load_model(
        model_name,
        model_version,
        device=torch.device(device),
        **kwargs,
    )


def embed_sequences(
    model,
    sequences: list[str],
    agg_fn: Callable | None = None,
    **kwargs,
):
    """Generate pooled or custom-aggregated representations."""
    sequences = [s.upper().replace("U", "T") for s in sequences]

    if agg_fn is not None:
        kwargs["agg_fn"] = agg_fn

    return model.embed(sequences, **kwargs)


def score_sequences(
    model,
    sequences: list[str],
    normalization: str = "mean",
    **kwargs,
):
    """Evaluate model-native sequence log-likelihood."""
    return model.sequence_score(
        sequences,
        normalization=normalization,
        **kwargs,
    )


def score_mutations(
    model,
    references: list[str],
    variants: list[str],
    **kwargs,
):
    """Evaluate masked marginal log-likelihood ratios."""
    return model.masked_marginal_llr(
        references,
        variants,
        **kwargs,
    )


def embed_dataframe(
    model,
    dataframe: pd.DataFrame,
    batch_size: int = 1,
    **kwargs,
):
    """Generate representations for a custom sequence table."""
    embedder = DatasetEmbedder.from_dataframe(
        model,
        dataframe,
        batch_size=batch_size,
        **kwargs,
    )

    return embedder.embed_dataset()

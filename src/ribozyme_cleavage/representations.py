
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
    # Upstream EmbeddingModel.__init__ disables autograd globally.
    # Scope that side effect to model loading, including on failure.
    with torch.no_grad():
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


def embed_rnafm_sequences(model, sequences: list[str]) -> torch.Tensor:
    """Return one upstream mean-pooled RNA-FM vector per sequence, in input order."""
    if not sequences:
        raise ValueError("No sequences supplied")
    rows = []
    with torch.inference_mode():
        for index, sequence in enumerate(sequences):
            sequence = sequence.upper().replace("T", "U")
            if not sequence or set(sequence) - set("ACGU"):
                raise ValueError(f"Invalid RNA sequence at index {index}")
            row = model.embed_sequence(sequence, agg_fn=torch.mean)
            if not isinstance(row, torch.Tensor) or tuple(row.shape) != (1, 640):
                raise ValueError(f"Expected RNA-FM embedding shape (1, 640) at index {index}")
            row = row.detach().cpu()
            if not torch.isfinite(row).all():
                raise ValueError(f"Nonfinite RNA-FM embedding at index {index}")
            rows.append(row)
    # Concatenate outside inference_mode to produce an ordinary tensor for training.
    return torch.cat(rows, dim=0)


def rnafm_token_embeddings(encoder, sequences, layers=(0, 4, 8, 12)):
    """Full-context nucleotide-only representations, with special tokens removed after inference."""
    layers = tuple(dict.fromkeys(layers))
    if not layers or any(layer < 0 or layer > 12 for layer in layers):
        raise ValueError("RNA-FM layers must lie in 0..12")
    converter = encoder.batch_converter
    alphabet = converter.alphabet
    if alphabet.k_mer != 1:
        raise ValueError("Expected nucleotide-level RNA-FM tokenizer")
    start = int(alphabet.prepend_bos)
    end_tokens = int(alphabet.append_eos)
    result = {layer: [] for layer in layers}
    encoder.model.eval()
    for sequence in sequences:
        sequence = sequence.upper().replace("T", "U")
        if not sequence or set(sequence) - set("ACGU"):
            raise ValueError("Invalid RNA sequence")
        _, _, tokens = converter([("", sequence)])
        if tokens.shape != (1, len(sequence)+start+end_tokens):
            raise ValueError("Unexpected tokenizer shape")
        if tokens.shape[1] > encoder.max_length:
            raise ValueError("Sequence exceeds RNA-FM context; do not silently chunk")
        expected = torch.tensor([alphabet.get_idx(base) for base in sequence])
        if not torch.equal(tokens[0, start:start+len(sequence)].cpu(), expected):
            raise ValueError("Token-to-nucleotide alignment failed")
        with torch.no_grad():
            output = encoder.model(tokens.to(encoder.device), repr_layers=list(layers))
            for layer in layers:
                row = output["representations"][layer][0, start:start+len(sequence)].detach().cpu()
                if row.shape != (len(sequence), 640) or not torch.isfinite(row).all():
                    raise ValueError(f"Invalid token representations at layer {layer}")
                result[layer].append(row)
    return result

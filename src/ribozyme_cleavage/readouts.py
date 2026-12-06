"""Compact, fixed readouts of contextual nucleotide embeddings."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from .diagnostics import matrix, core_bounds, rho


def fixed_readouts(sequences, token_rows, half_window=16):
    """Match windows relative to the conserved motif end, not a structural alignment."""
    if len(sequences) != len(token_rows) or half_window < 1:
        raise ValueError("Invalid sequence/window input")
    result = {name: [] for name in ("Full mean", "Full mean + SD", "Window mean", "Window positional")}
    for seq, tokens in zip(sequences, token_rows):
        h = matrix(tokens)
        _, _, end = core_bounds(seq)
        if len(h) != len(seq) or end < half_window or end + half_window > len(h):
            raise ValueError("Invalid token alignment or insufficient window context")
        window = h[end-half_window:end+half_window]
        result["Full mean"].append(h.mean(axis=0))
        result["Full mean + SD"].append(np.concatenate((h.mean(axis=0), h.std(axis=0))))
        result["Window mean"].append(window.mean(axis=0))
        result["Window positional"].append(window.ravel() / np.sqrt(len(window)))
    return {name: np.stack(rows) for name, rows in result.items()}


def pooling_loss(a, b):
    a, b = matrix(a), matrix(b)
    if a.shape != b.shape:
        raise ValueError("Position-matched tensors required")
    delta = b-a
    local = np.linalg.norm(delta, axis=1)
    pooled = np.linalg.norm(delta.mean(axis=0))
    return {"pooled_L2": pooled, "positional_RMS": np.sqrt(np.mean(local**2)),
            "mean_local_L2": local.mean(),
            "coherence": pooled/local.mean() if local.mean() else np.nan}


def ridge_predict(train, y, test, relative_alpha=1.0):
    """Dual ridge with intercept; penalty is relative to training Gram spectral norm."""
    train, test, y = np.asarray(train), np.asarray(test), np.asarray(y)
    if relative_alpha <= 0 or not np.isfinite(relative_alpha):
        raise ValueError("Use a finite positive ridge penalty")
    center = train.mean(axis=0)
    a, b = train-center, test-center
    gram = a @ a.T
    scale = np.linalg.eigvalsh(gram)[-1]
    if scale <= 0:
        return np.full(len(test), y.mean())
    dual = np.linalg.solve(gram + relative_alpha*scale*np.eye(len(train)), y-y.mean())
    return y.mean() + (b @ a.T) @ dual


def compare(readouts, y, labels, relative_alpha=1.0):
    """Same fixed ridge and fold-local mean for every frozen readout."""
    y = np.asarray(y, dtype=float)
    if y.ndim != 1 or len(y) != len(labels) or len(y) < 3 or not np.isfinite(y).all():
        raise ValueError("Invalid targets")
    records, summary = [], []
    for name, features in {"Training mean": None, **readouts}.items():
        x = matrix(features) if features is not None else None
        if x is not None and len(x) != len(y):
            raise ValueError("Feature/target count mismatch")
        pred = np.empty(len(y))
        for i in range(len(y)):
            train = np.arange(len(y)) != i
            pred[i] = y[train].mean() if x is None else ridge_predict(x[train], y[train], x[i:i+1], relative_alpha)[0]
        summary.append({"readout": name, "dimensions": 0 if x is None else x.shape[1],
                        "distance_rho": np.nan if x is None else rho(pdist(x), pdist(y[:,None], 'cityblock')),
                        "LOOCV_RMSE": np.sqrt(np.mean((pred-y)**2)), "LOOCV_MAE": np.mean(np.abs(pred-y))})
        records.extend({"readout": name, "construct": label, "measured": actual, "held_out": estimate}
                       for label, actual, estimate in zip(labels, y, pred))
    return pd.DataFrame(summary), pd.DataFrame(records)

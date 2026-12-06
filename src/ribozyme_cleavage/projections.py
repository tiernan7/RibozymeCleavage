"""Outcome-informed linear projections of frozen representations.

All fitted quantities depend only on the rows passed to the fit functions.
Use transform() on new rows without refitting or consulting their labels.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def _array(x):
    if hasattr(x, "detach"):
        x = x.detach().cpu().numpy()
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 2 or not np.isfinite(x).all():
        raise ValueError("Expected a finite two-dimensional feature matrix")
    return x


def association(x, y, metric="pearson"):
    x, y = np.asarray(x), np.asarray(y)
    if metric not in ("pearson", "spearman"):
        raise ValueError("metric must be pearson or spearman")
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    if metric == "spearman":
        return float(spearmanr(x, y).statistic)
    return float(np.corrcoef(x, y)[0, 1])


def _decompose(X, y):
    X = _array(X)
    y = np.asarray(y, dtype=float)
    if len(X) < 3 or y.shape != (len(X),) or not np.isfinite(y).all() or np.ptp(y) == 0:
        raise ValueError("Need at least three rows and finite, nonconstant scalar targets")
    mean = X.mean(axis=0)
    U, s, Vt = np.linalg.svd(X - mean, full_matrices=False)
    rank = np.sum(s > s[0] * max(X.shape) * np.finfo(float).eps)
    if not rank:
        raise ValueError("No nonconstant feature directions")
    return mean, U[:, :rank], s[:rank], Vt[:rank], y - y.mean()


@dataclass
class Projection:
    mean: np.ndarray
    directions: np.ndarray  # features x reduced dimension
    name: str
    details: dict

    def transform(self, X):
        X = _array(X)
        if X.shape[1] != len(self.mean):
            raise ValueError("Feature dimension differs from fitted projection")
        return (X - self.mean) @ self.directions


def fit_pca(X, y, k=1, metric="spearman", selection="correlation"):
    """Rank ordinary PCs by absolute target correlation or by variance."""
    mean, U, s, Vt, yc = _decompose(X, y)
    if not 1 <= k <= len(s):
        raise ValueError(f"k must lie in 1..{len(s)}")
    if selection not in ("correlation", "variance"):
        raise ValueError("Unknown PCA selection rule")
    scores = U * s
    corr = np.array([association(z, yc, metric) for z in scores.T])
    order = (np.argsort(-np.abs(np.nan_to_num(corr)), kind="stable")
             if selection == "correlation" else np.arange(len(s)))
    selected = order[:k]
    # Orient each axis toward increasing target for reproducible interpretation.
    signs = np.where(corr[selected] < 0, -1., 1.)
    directions = Vt[selected].T * signs
    return Projection(mean, directions, f"{selection} PCA k={k}",
                      {"pc_indices": selected + 1, "pc_correlations": corr,
                       "explained_variance": s**2 / np.sum(s**2)})


def fit_supervised(X, y, method="regularized_cca", relative_alpha=0.01):
    """Fit a scalar-response covariance or regularized correlation direction.

    PLS1 maximizes squared covariance under a unit Euclidean norm constraint.
    Regularized CCA maximizes squared Pearson correlation with a penalty in
    the projected-variance denominator. alpha = relative_alpha * largest s^2.
    An alpha of zero uses the minimum-norm pseudoinverse direction.
    """
    mean, U, s, Vt, yc = _decompose(X, y)
    if method == "pls":
        coefficients = s * (U.T @ yc)
        alpha = None
    elif method == "regularized_cca":
        if not np.isfinite(relative_alpha) or relative_alpha < 0:
            raise ValueError("relative_alpha must be finite and nonnegative")
        alpha = relative_alpha * s[0]**2
        coefficients = s / (s**2 + alpha) * (U.T @ yc)
    else:
        raise ValueError("Unknown supervised projection method")
    w = Vt.T @ coefficients
    norm = np.linalg.norm(w)
    if norm == 0:
        raise ValueError("No outcome-associated linear direction")
    return Projection(mean, (w / norm)[:, None], method,
                      {"alpha": alpha, "relative_alpha": relative_alpha,
                       "pc_direction_weights": coefficients / norm,
                       "explained_variance": s**2 / np.sum(s**2)})


def linear_readout(projection, X_train, y_train, X_test):
    """Same intercept + least-squares readout for all reduced representations.

    Predictions are deliberately not clipped, so extrapolation is visible.
    """
    Z = projection.transform(X_train)
    Z_test = projection.transform(X_test)
    design = np.column_stack([np.ones(len(Z)), Z])
    coef = np.linalg.lstsq(design, y_train, rcond=None)[0]
    return np.column_stack([np.ones(len(Z_test)), Z_test]) @ coef


def evaluate_projections(X, y, fitters, labels=None):
    """Full-data fit and fold-local leave-one-out fits with fixed settings.

    Each fitter must accept (X_train, y_train). No projection or readout fitted
    to the full dataset is reused in the held-out predictions.
    """
    X, y = _array(X), np.asarray(y, dtype=float)
    if len(X) < 4 or y.shape != (len(X),):
        raise ValueError("Need at least four labeled rows")
    labels = np.arange(len(X)) if labels is None else list(labels)
    if len(labels) != len(X):
        raise ValueError("Label count mismatch")
    predictions, summary, folds = [], [], []
    methods = {"Training mean": None, **fitters}
    for name, fitter in methods.items():
        model = fitter(X, y) if fitter is not None else None
        fitted = (linear_readout(model, X, y, X) if model is not None
                  else np.full(len(y), y.mean()))
        heldout = np.empty(len(y))
        for i in range(len(y)):
            train = np.arange(len(y)) != i
            if fitter is None:
                heldout[i] = y[train].mean()
            else:
                fold = fitter(X[train], y[train])
                heldout[i] = linear_readout(fold, X[train], y[train], X[i:i+1])[0]
                # Sign-invariant alignment to the full-data first direction,
                # descriptive stability only (not used in prediction).
                alignment = abs(float(fold.directions[:, 0] @ model.directions[:, 0]))
                folds.append({"method": name, "held_out": labels[i],
                              "axis_alignment": alignment,
                              "selected_PCs": tuple(fold.details.get("pc_indices", []))})
        summary.append({"method": name,
                        "dimensions": 0 if model is None else model.directions.shape[1],
                        "in_sample_RMSE": np.sqrt(np.mean((fitted-y)**2)),
                        "LOOCV_RMSE": np.sqrt(np.mean((heldout-y)**2)),
                        "LOOCV_MAE": np.mean(np.abs(heldout-y)),
                        "LOOCV_Spearman": association(heldout,y,"spearman")})
        predictions.extend({"method":name, "construct":label, "measured":actual,
                            "in_sample":pred, "held_out":test}
                           for label,actual,pred,test in zip(labels,y,fitted,heldout))
    return pd.DataFrame(summary), pd.DataFrame(predictions), pd.DataFrame(folds)


"""Core PyTorch training and evaluation utilities."""

import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset


def make_dataloader(X, y, batch_size=32, shuffle=True):
    """Construct a dataloader from features and targets."""

    X = torch.as_tensor(X, dtype=torch.float32)
    y = torch.as_tensor(y, dtype=torch.float32)

    return DataLoader(
        TensorDataset(X, y),
        batch_size=batch_size,
        shuffle=shuffle,
    )


@torch.enable_grad()
def train_epoch(model, loader, optimizer, loss_fn, device):
    """Perform one epoch of gradient-based optimization."""

    if torch.is_inference_mode_enabled():
        raise RuntimeError('Training must run outside torch.inference_mode()')
    if not any(p.requires_grad for p in model.parameters()):
        raise ValueError('Prediction head has no trainable parameters')
    model.train()
    total_loss = 0.0

    for X, y in loader:
        X, y = X.to(device), y.to(device)

        optimizer.zero_grad()

        predictions = model(X).reshape_as(y)
        loss = loss_fn(predictions, y)

        loss.backward()
        optimizer.step()

        total_loss += loss.item() * len(X)

    return total_loss / len(loader.dataset)


@torch.no_grad()
def evaluate(model, loader, loss_fn, device):
    """Evaluate prediction loss without updating parameters."""

    model.eval()
    total_loss = 0.0

    for X, y in loader:
        X, y = X.to(device), y.to(device)

        predictions = model(X).reshape_as(y)
        loss = loss_fn(predictions, y)

        total_loss += loss.item() * len(X)

    return total_loss / len(loader.dataset)


def fit(
    model,
    train_loader,
    optimizer,
    loss_fn,
    epochs=100,
    val_loader=None,
    device="cpu",
):
    """Train a model and return its loss history."""

    model.to(device)

    history = {"train_loss": [], "val_loss": []}

    for epoch in range(epochs):

        train_loss = train_epoch(
            model, train_loader, optimizer, loss_fn, device
        )

        history["train_loss"].append(train_loss)

        if val_loader is not None:
            val_loss = evaluate(
                model, val_loader, loss_fn, device
            )

            history["val_loss"].append(val_loss)

    return history


@torch.no_grad()
def predict(model, X, device="cpu"):
    """Generate predictions from input features."""

    model.eval()
    model.to(device)

    X = torch.as_tensor(
        X, dtype=torch.float32, device=device
    )

    return model(X).cpu()

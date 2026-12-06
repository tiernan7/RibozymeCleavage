
"""PyTorch models for ribozyme cleavage prediction."""

import torch
from torch import nn


class LinearCleavageHead(nn.Module):
    """Linear predictor of cleavage fraction."""

    def __init__(self, input_dim: int):
        super().__init__()

        self.linear = nn.Linear(input_dim, 1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return torch.sigmoid(self.linear(x))


class NonlinearCleavageHead(nn.Module):
    """Small nonlinear predictor for comparison."""

    def __init__(
        self,
        input_dim: int,
        hidden_dim: int = 4,
    ):
        super().__init__()

        self.network = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.Tanh(),
            nn.Linear(hidden_dim, 1),
            nn.Sigmoid(),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.network(x)

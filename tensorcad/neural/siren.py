"""SIREN-style periodic implicit field (architecture implementation, not upstream weights)."""
from __future__ import annotations

import math
from typing import cast

import torch
from torch import Tensor, nn

from .field import FieldConfig


class SineLayer(nn.Module):  # type: ignore[misc]
    def __init__(self, inputs: int, outputs: int, omega: float, *, first: bool = False) -> None:
        super().__init__()
        self.linear = nn.Linear(inputs, outputs)
        self.omega = omega
        bound = 1 / inputs if first else math.sqrt(6 / inputs) / omega
        with torch.no_grad():
            self.linear.weight.uniform_(-bound, bound)

    def forward(self, x: Tensor) -> Tensor:
        return cast(Tensor, torch.sin(self.omega * self.linear(x)))


class ConditionalSiren(nn.Module):  # type: ignore[misc]
    """Same points/state interface as ConditionalTSDF; separate architecture identity."""

    architecture_id = "tensorcad.siren.v1"

    def __init__(self, config: FieldConfig, omega: float = 30.) -> None:
        super().__init__()
        if config.layers < 1 or config.width < 1 or config.state_dim < 1:
            raise ValueError("positive architecture dimensions required")
        if not math.isfinite(omega) or omega <= 0:
            raise ValueError("positive finite frequency required")
        self.config = config
        self.omega = omega
        layers: list[nn.Module] = [SineLayer(3 + config.state_dim, config.width, omega, first=True)]
        layers.extend(SineLayer(config.width, config.width, omega) for _ in range(config.layers - 1))
        final = nn.Linear(config.width, 1)
        bound = math.sqrt(6 / config.width) / omega
        with torch.no_grad():
            final.weight.uniform_(-bound, bound)
        layers.append(final)
        self.network = nn.Sequential(*layers)

    def forward(self, points: Tensor, state: Tensor) -> Tensor:
        return cast(Tensor, self.network(torch.cat((points, state.reshape(len(points), -1)), dim=1)).squeeze(1))

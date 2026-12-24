"""Latent-conditioned implicit decoder inspired by DeepSDF; no pretrained weights."""
from __future__ import annotations

from typing import cast

import torch
from torch import Tensor, nn

from .field import FieldConfig


class LatentDistanceField(nn.Module):  # type: ignore[misc]
    """Decode coordinates and latent state to an unconstrained distance estimate."""

    architecture_id = "tensorcad.latent_distance.v1"

    def __init__(self, config: FieldConfig) -> None:
        super().__init__()
        if min(config.width, config.layers, config.state_dim) < 1:
            raise ValueError("positive architecture dimensions required")
        self.config = config
        inputs = 3 + config.state_dim
        self.skip = config.layers // 2
        self.layers = nn.ModuleList(
            nn.Linear(inputs if i == 0 else config.width + (inputs if i == self.skip else 0), config.width)
            for i in range(config.layers)
        )
        self.output = nn.Linear(config.width, 1)

    def forward(self, points: Tensor, state: Tensor) -> Tensor:
        if points.ndim != 2 or points.shape[1] != 3:
            raise ValueError("points must be Nx3")
        if state.shape != (len(points), self.config.state_dim):
            raise ValueError("state must be Nxlatent_dim")
        inputs = torch.cat((points, state), dim=1)
        h = inputs
        for i, layer in enumerate(self.layers):
            if i and i == self.skip:
                h = torch.cat((h, inputs), dim=1)
            h = torch.relu(layer(h))
        return cast(Tensor, self.output(h).squeeze(1))

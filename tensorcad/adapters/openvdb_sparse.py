"""Optional OpenVDB sparse scalar storage; not an SDF reconstruction algorithm."""
from __future__ import annotations

import math
from collections.abc import Iterable
from typing import Any


def sparse_samples(
    samples: Iterable[tuple[tuple[int, int, int], float]], *, background: float, voxel_size: float
) -> Any:
    """Store explicit active index-space samples in a FloatGrid.

    Inactive values equal background. Caller owns sign and distance semantics.
    """
    import openvdb as vdb

    if not math.isfinite(background) or not math.isfinite(voxel_size) or voxel_size <= 0:
        raise ValueError("finite background and positive voxel size required")
    grid = vdb.FloatGrid(background=background)
    grid.transform = vdb.createLinearTransform(voxelSize=voxel_size)
    accessor = grid.getAccessor()
    for index, value in samples:
        if len(index) != 3 or any(type(i) is not int for i in index):
            raise ValueError("integer 3D index required")
        if not math.isfinite(value):
            raise ValueError("finite sample required")
        accessor.setValueOn(index, float(value))
    return grid

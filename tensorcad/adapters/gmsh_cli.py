"""External Gmsh executable adapter; no bundled Gmsh code or Python binding."""
from __future__ import annotations

import math
import subprocess
import tempfile
from pathlib import Path


def mesh_step(
    source: Path, destination: Path, *, max_size: float, executable: str = "gmsh",
    timeout: float = 300,
) -> None:
    """Mesh closed STEP volumes using an installed Gmsh executable.

    Output is MSH 4.1. This does not construct an exterior fluid domain.
    """
    if not source.is_file() or source.suffix.lower() not in {".step", ".stp"}:
        raise ValueError("existing STEP input required")
    if destination.suffix.lower() != ".msh":
        raise ValueError("MSH output required")
    if not math.isfinite(max_size) or max_size <= 0:
        raise ValueError("positive finite mesh size required")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("positive finite timeout required")
    with tempfile.TemporaryDirectory(dir=destination.parent) as directory:
        output = Path(directory) / "mesh.msh"
        subprocess.run(
            [executable, str(source.resolve()), "-3", "-format", "msh41",
             "-clmax", str(max_size), "-o", str(output)],
            check=True, timeout=timeout, capture_output=True, text=True,
        )
        if not output.is_file() or output.stat().st_size == 0:
            raise RuntimeError("Gmsh produced no mesh")
        output.replace(destination)

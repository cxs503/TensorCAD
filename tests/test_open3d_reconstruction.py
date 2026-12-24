import numpy as np
import pytest

pytest.importorskip("open3d")

from tensorcad.adapters.open3d_reconstruction import reconstruct_surface  # noqa: E402


def test_sphere_reconstruction():
    i = np.arange(2048, dtype=np.float64)
    z = 1 - 2*(i+.5)/len(i)
    theta = i * np.pi * (3-np.sqrt(5))
    r = np.sqrt(1-z*z)
    p = np.column_stack((r*np.cos(theta), r*np.sin(theta), z))
    v, f, density = reconstruct_surface(p, p, depth=6)
    assert len(f) > 0 and len(density) == len(v)
    assert f.min() >= 0 and f.max() < len(v)
    error = np.abs(np.linalg.norm(v, axis=1)-1)
    assert np.quantile(error, .95) < .03

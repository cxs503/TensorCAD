import numpy as np
import torch
from tensorcad.neural.curvature_energy import revolution_energy, revolution_energy_kernel


def test_sphere_energy():
    nodes, weights = np.polynomial.legendre.leggauss(32)
    t = torch.tensor((nodes+1)*np.pi/2, dtype=torch.float64)
    w = torch.tensor(weights*np.pi/2, dtype=t.dtype)
    def args(R):
        return R*t.sin(), R*torch.stack((t.sin(), t.cos()), -1), R*torch.stack((t.cos(), -t.sin()), -1), w
    R = torch.tensor(2., dtype=t.dtype)
    def energy(R):
        return torch.stack(revolution_energy_kernel(*args(R)))
    torch.testing.assert_close(torch.stack(revolution_energy(*args(R))), torch.full((2,), 4*torch.pi, dtype=t.dtype))
    torch.testing.assert_close(torch.func.jacfwd(energy)(R), torch.zeros(2, dtype=t.dtype), atol=1e-12, rtol=0)

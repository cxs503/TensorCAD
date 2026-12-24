import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("safetensors")

from tensorcad.neural.field import FieldConfig  # noqa: E402
from tensorcad.neural.latent_field import LatentDistanceField  # noqa: E402


def test_latent_field_gradcheck():
    torch.manual_seed(42)
    model = LatentDistanceField(FieldConfig(width=16, layers=4, state_dim=8)).double()
    p = torch.randn(5, 3, dtype=torch.float64, requires_grad=True)
    z = torch.randn(5, 8, dtype=torch.float64, requires_grad=True)
    assert model(p, z).shape == (5,)
    assert torch.autograd.gradcheck(model, (p, z))

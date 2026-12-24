import torch
from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction
from tensorcad.neural.suboff_derivatives import suboff_interior_derivatives


def test_suboff_derivatives():
    x = torch.tensor([.1,.5,1.5,2.5,3.5,4.2,4.32],dtype=torch.float64)
    r,d,dd = suboff_interior_derivatives(x)
    def ref(x):
        return torch.tensor([SUBOFF_RADIUS_M*suboff_radius_fraction(float(t)/SUBOFF_LENGTH_M) for t in x],dtype=x.dtype)
    h=1e-5
    torch.testing.assert_close(r,ref(x),atol=1e-12,rtol=1e-10)
    torch.testing.assert_close(d,(ref(x+h)-ref(x-h))/(2*h),atol=1e-6,rtol=1e-5)
    torch.testing.assert_close(dd,(ref(x+h)-2*ref(x)+ref(x-h))/h**2,atol=1e-4,rtol=1e-4)

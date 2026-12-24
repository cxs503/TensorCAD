import torch
from tensorcad.neural.axisymmetric_field import fixed_bracket_intersection


def test_cylinder_crossing():
    R = torch.tensor(2.,dtype=torch.float64,requires_grad=True)
    a = torch.tensor([[1.,3.,0.]],dtype=R.dtype)
    b = torch.tensor([[1.,1.,0.]],dtype=R.dtype)
    q = fixed_bracket_intersection(a,b,lambda x: R.expand_as(x))
    torch.testing.assert_close(q,torch.tensor([.5],dtype=R.dtype))
    grad, = torch.autograd.grad(q.sum(),R)
    torch.testing.assert_close(grad,torch.tensor(-.5,dtype=R.dtype))

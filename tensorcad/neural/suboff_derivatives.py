"""Interior axial derivatives of the canonical SUBOFF profile."""
import torch
from tensorcad import suboff as s


def _radius(x):
    z = x / s.FEET_TO_METRES
    u = .3*z-1
    bow = s._BOW_C1*z*u**4+s._BOW_C2*z*z*u**3+1-u**4*(1.2*z+1)
    k = (s._STERN_END_FT-z)/3.333333
    r, a, b = s._TAPER_R1, s._TAPER_K0, s._TAPER_K1
    taper = r*r+r*a*k*k+(20-20*r*r-4*r*a-b/3)*k**3+(-45+45*r*r+6*r*a+b)*k**4+(36-36*r*r-4*r*a-b)*k**5+(-10+10*r*r+r*a+b/3)*k**6
    tail = 1-(s._TAIL_K*z-s._TAIL_C)**2
    # Safe inactive branches avoid NaN propagation through AD.
    is_bow = z < s._BOW_END_FT
    is_taper = (z > s._MID_END_FT) & (z <= s._STERN_END_FT)
    is_tail = z > s._STERN_END_FT
    one = torch.ones_like(z)
    return s.SUBOFF_RADIUS_M*torch.where(is_bow, torch.where(is_bow,bow,one)**s._BOW_EXPONENT,
        torch.where(is_taper, torch.where(is_taper,taper,one).sqrt(),
        torch.where(is_tail,s._TAIL_SCALE*torch.where(is_tail,tail,one).sqrt(),one)))


def suboff_interior_derivatives(x):
    """Return radius and two axial derivatives at regular interior points."""
    if x.ndim != 1 or not x.is_floating_point() or not bool(torch.isfinite(x).all()):
        raise ValueError("finite floating axial vector required")
    z = x/s.FEET_TO_METRES
    if not bool(((z > 0)&(z < s._LENGTH_FT)).all()):
        raise ValueError("exclude endpoints")
    for join in (s._BOW_END_FT,s._MID_END_FT,s._STERN_END_FT):
        if bool((abs(z-join) <= 1e-10).any()):
            raise ValueError("evaluate joins separately")
    d = torch.func.grad(_radius)
    result = tuple(torch.vmap(f)(x) for f in (_radius,d,torch.func.grad(d)))
    if not all(bool(torch.isfinite(t).all()) for t in result) or not bool((result[0]>0).all()):
        raise ValueError("nonregular profile")
    return result

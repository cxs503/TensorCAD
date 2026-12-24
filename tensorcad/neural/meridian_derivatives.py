"""Shape derivatives in axial coordinates for smooth interior meridian samples."""
import torch


def deformed_radius_derivatives(x, radius, first, second, coefficients, length, scale):
    """Return r, dr/dx, d2r/dx2 for exponential sine deformation.

    Base derivatives must be supplied in physical axial units. Scale is
    constant with respect to x, but may depend on design coefficients.
    Interior smooth samples only; no pole or join regularity implied.
    """
    k = torch.arange(1, coefficients.numel()+1, dtype=x.dtype, device=x.device)
    omega = torch.pi*k/length
    phase = x[..., None]*omega
    sine, cosine = phase.sin(), phase.cos()
    h = sine @ coefficients
    hp = (cosine*omega) @ coefficients
    hpp = -(sine*omega.square()) @ coefficients
    factor = scale*torch.exp(h)
    return (factor*radius, factor*(first+radius*hp),
            factor*(second+2*first*hp+radius*(hpp+hp.square())))

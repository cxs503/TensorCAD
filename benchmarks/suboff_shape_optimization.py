"""Geometry-only benchmark; run as python -m benchmarks.suboff_shape_optimization."""
import json
import time
import math
from tensorcad.neural.suboff_derivatives import suboff_interior_derivatives
from tensorcad.neural.meridian_derivatives import deformed_radius_derivatives
from tensorcad.neural.revolution_curvature import principal_curvature_kernel
import torch

from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction
from tensorcad.neural.meridian_properties import meridian_measures, meridian_measures_kernel
from tensorcad.neural.constraint_exchange import optimize_exchange


def sample(n):
    x = torch.linspace(0, SUBOFF_LENGTH_M, n+1, dtype=torch.float64)
    r = torch.tensor([SUBOFF_RADIUS_M*suboff_radius_fraction(i/n)
                      for i in range(n+1)], dtype=x.dtype)
    return x, r


def run(modes, n=128, constraint_n=1024, validation_n=32768, jacobian_mode="forward", coefficient_bound=1.0, exchange_n=8192, curvature_factor=None):
    if not 0 < coefficient_bound <= 2:
        raise ValueError("coefficient bound must be in (0, 2]")
    if not 0 < n < constraint_n < exchange_n < validation_n or exchange_n % constraint_n:
        raise ValueError("require ordered resolutions and nested exchange grid")
    x, r = sample(n)
    v, a = meridian_measures(x, r)
    xc, rc = sample(constraint_n)
    target = meridian_measures(xc, rc)[0].item()
    k = torch.arange(1, modes+1, dtype=x.dtype)

    def raw(xx, rr, q):
        return rr*torch.exp(torch.sin(torch.pi*xx[:, None]/SUBOFF_LENGTH_M*k)@q)

    def scale(q):
        return (target/meridian_measures_kernel(xc, raw(xc, rc, q))[0]).sqrt()

    def shape(q):
        return x, raw(x, r, q)*scale(q)

    def objective(q):
        return meridian_measures(*shape(q))[1]/a

    xe, re = sample(exchange_n)

    def constraints(q):
        return raw(xe, re, q)*scale(q)/SUBOFF_RADIUS_M-1

    if curvature_factor is not None:
        if not math.isfinite(curvature_factor) or curvature_factor < 1:
            raise ValueError("curvature factor must be finite and >= 1")
        # Interior window only: endpoints and joins require separate qualification.
        def curvature_samples(count):
            xx = SUBOFF_LENGTH_M*(.01+.98*(torch.arange(count,dtype=x.dtype)+.5)/count)
            base = suboff_interior_derivatives(xx)
            def curvature(q):
                rr, dr, ddr = deformed_radius_derivatives(xx, *base, q, SUBOFF_LENGTH_M, scale(q))
                return principal_curvature_kernel(rr, torch.stack((torch.ones_like(dr),dr),-1),
                                                   torch.stack((torch.zeros_like(ddr),ddr),-1))
            limit = curvature_factor*curvature(torch.zeros(modes,dtype=x.dtype)).abs().amax().item()
            return curvature, limit
        kc, limit = curvature_samples(exchange_n)
        kd, _ = curvature_samples(validation_n)
        radius_constraints = constraints
        def constraints(q):
            return torch.cat((radius_constraints(q), (kc(q).abs()/limit-1).flatten()))
        initial_ids = list(range(0, exchange_n+1, exchange_n//constraint_n))
        initial_ids += [exchange_n+1+2*i+j for i in range(0,exchange_n,exchange_n//constraint_n) for j in (0,1)]
    else:
        initial_ids = range(0, exchange_n+1, exchange_n//constraint_n)
    start = time.perf_counter()
    result, history = optimize_exchange(objective, constraints, [0.]*modes,
                                  initial_ids,
                                  jacobian_mode=jacobian_mode,
                                  bounds=[(-coefficient_bound, coefficient_bound)]*modes)
    elapsed = time.perf_counter()-start
    q = torch.tensor(result.x, dtype=x.dtype)
    xd, rd = sample(validation_n)
    vd, ad = meridian_measures(xd, rd)
    # Apply the coarse design's radial scaling unchanged on the dense grid.
    dense = raw(xd, rd, q)*scale(q)
    vf, af = meridian_measures(xd, dense)
    curvature_max = float(kd(q).abs().amax()) if curvature_factor is not None else None
    curvature_pass = curvature_factor is None or curvature_max <= limit*(1+1e-6)
    return dict(curvature_factor=curvature_factor, curvature_max=curvature_max, curvature_limit=limit if curvature_factor is not None else None, curvature_pass=curvature_pass, exchange_segments=exchange_n, exchange_history=history, coefficient_bound=coefficient_bound, jacobian_mode=jacobian_mode, optimization_seconds=elapsed, modes=modes, segments=n, constraint_segments=constraint_n, validation_segments=validation_n,
                coefficients=result.x.tolist(), iterations=int(result.nit),
                coarse_area_ratio=float(result.fun),
                dense_area_ratio=float(af/ad),
                dense_relative_volume_error=float(abs(vf/vd-1)),
                dense_max_radius_ratio=float(dense.max()/SUBOFF_RADIUS_M),
                dense_pass=bool(curvature_pass and af<ad and abs(vf/vd-1)<=1e-3
                                and dense.max()/SUBOFF_RADIUS_M<=1+1e-6))


if __name__ == "__main__":
    records = []
    for bound in (0.25, 0.5, 1.0):
        for modes in (4, 8, 16, 32):
            try:
                records.append(run(modes, coefficient_bound=bound))
            except Exception as exc:
                records.append(dict(modes=modes, coefficient_bound=bound, error=str(exc), dense_pass=False))
    print(json.dumps(records, indent=2))
    raise SystemExit(0 if all(r["dense_pass"] for r in records) else 1)

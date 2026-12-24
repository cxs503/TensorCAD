"""Adaptive exchange for finite sampled inequality constraints."""
import numpy as np
import torch
from .constrained_optimizer import minimize_constrained


def optimize_exchange(objective, sampled_constraints, initial, initial_indices,
                      *, bounds=None, exchange_tolerance=1e-8, max_rounds=8,
                      tolerance=1e-10, maxiter=300, jacobian_mode="forward"):
    """Add violated sampled inequalities, warm-start, and fail on exhausted rounds.

    sampled_constraints(q) returns a fixed vector of inequalities <= 0.
    This certifies only that finite sample set, not continuous geometry.
    """
    if max_rounds < 1 or not np.isfinite(exchange_tolerance) or exchange_tolerance < tolerance:
        raise ValueError("invalid exchange controls")
    q = np.asarray(initial, dtype=np.float64)
    def evaluate(q):
        values = sampled_constraints(torch.tensor(q, dtype=torch.float64)).detach().numpy()
        if values.ndim != 1 or not values.size or not np.isfinite(values).all():
            raise ValueError("finite vector of sampled constraints required")
        return values
    size = evaluate(q).size
    active = np.unique(np.asarray(initial_indices, dtype=np.int64))
    if not active.size or active.min() < 0 or active.max() >= size:
        raise ValueError("invalid initial constraint indices")
    history = []
    for _ in range(max_rounds):
        ids = torch.tensor(active, dtype=torch.long)
        result = minimize_constrained(objective, lambda p: sampled_constraints(p)[ids],
                                      q, bounds=bounds, tolerance=tolerance,
                                      maxiter=maxiter, jacobian_mode=jacobian_mode)
        q = result.x
        residual = evaluate(q)
        if residual.size != size:
            raise ValueError("constraint vector changed size")
        violated = np.flatnonzero(residual > exchange_tolerance)
        history.append(dict(active_count=int(active.size), maximum_residual=float(residual.max()),
                            iterations=int(result.nit)))
        if not violated.size:
            return result, history
        expanded = np.union1d(active, violated)
        if expanded.size == active.size:
            raise RuntimeError("exchange stalled with violated active constraints")
        active = expanded
    raise RuntimeError("constraint exchange exhausted without feasibility")

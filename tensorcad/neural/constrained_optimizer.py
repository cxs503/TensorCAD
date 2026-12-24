"""Optional SciPy constrained optimizer using real Torch derivatives."""
import numpy as np
import torch


def minimize_constrained(objective, inequalities, initial, *, maxiter=200, tolerance=1e-8, jacobian_mode="reverse", bounds=None):
    """Minimize scalar objective subject to vector inequalities <= 0.

    CPU FP64 only. Return SciPy result; reject failed or infeasible solutions.
    """
    from scipy.optimize import minimize

    if jacobian_mode not in {"reverse", "forward"}:
        raise ValueError("unknown Jacobian mode")
    initial = np.asarray(initial, dtype=np.float64)
    if initial.ndim != 1 or not initial.size or not np.isfinite(initial).all():
        raise ValueError("finite nonempty initial vector required")

    if bounds is not None:
        bounds = np.asarray(bounds, dtype=np.float64)
        if bounds.shape != (initial.size, 2) or not np.isfinite(bounds).all():
            raise ValueError("finite lower/upper bounds required for every variable")
        if np.any(bounds[:, 0] > bounds[:, 1]) or np.any(initial < bounds[:, 0]) or np.any(initial > bounds[:, 1]):
            raise ValueError("invalid bounds or initial point outside bounds")

    def tensor(p):
        return torch.tensor(p, dtype=torch.float64, requires_grad=True)

    def value_grad(p):
        q = tensor(p)
        value = objective(q)
        grad, = torch.autograd.grad(value, q)
        return float(value.detach()), grad.detach().numpy()

    def residual(p):
        return -inequalities(tensor(p)).detach().numpy()

    def jacobian(p):
        q = tensor(p)
        if jacobian_mode == "forward":
            jac = torch.func.jacfwd(inequalities)(q)
        else:
            jac = torch.autograd.functional.jacobian(inequalities, q)
        return -jac.detach().numpy()

    result = minimize(value_grad, initial, jac=True, method="SLSQP", bounds=bounds,
                      constraints=[{"type": "ineq", "fun": residual, "jac": jacobian}],
                      options={"maxiter": maxiter, "ftol": tolerance})
    final = residual(result.x)
    if not result.success or not np.isfinite(final).all() or np.any(final < -tolerance):
        raise RuntimeError(f"constrained optimization failed: {result.message}")
    if not np.isfinite(result.x).all() or not np.isfinite(result.fun):
        raise RuntimeError("nonfinite optimization result")
    if bounds is not None and (np.any(result.x < bounds[:, 0]-tolerance) or np.any(result.x > bounds[:, 1]+tolerance)):
        raise RuntimeError("optimization result outside bounds")
    return result

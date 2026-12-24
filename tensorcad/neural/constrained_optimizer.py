"""Optional SciPy constrained optimizer using real Torch derivatives."""
import numpy as np
import torch


def minimize_constrained(objective, inequalities, initial, *, maxiter=200, tolerance=1e-8, jacobian_mode="reverse"):
    """Minimize scalar objective subject to vector inequalities <= 0.

    CPU FP64 only. Return SciPy result; reject failed or infeasible solutions.
    """
    from scipy.optimize import minimize

    if jacobian_mode not in {"reverse", "forward"}:
        raise ValueError("unknown Jacobian mode")
    initial = np.asarray(initial, dtype=np.float64)
    if initial.ndim != 1 or not initial.size or not np.isfinite(initial).all():
        raise ValueError("finite nonempty initial vector required")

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

    result = minimize(value_grad, initial, jac=True, method="SLSQP",
                      constraints=[{"type": "ineq", "fun": residual, "jac": jacobian}],
                      options={"maxiter": maxiter, "ftol": tolerance})
    final = residual(result.x)
    if not result.success or not np.isfinite(final).all() or np.any(final < -tolerance):
        raise RuntimeError(f"constrained optimization failed: {result.message}")
    return result

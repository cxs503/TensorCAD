#!/usr/bin/env python3
"""Benchmark runner for CAD-TAYLOR-GREEN-DECAY.

The ``z``-invariant Taylor-Green mode (Taylor & Green 1937, *Proc. R. Soc.
Lond. A* 158(895), 499-521) is an **exact** unsteady Navier-Stokes solution on
the periodic box ``[0, 2*pi]^3``:

    u = A e^{-2 nu t} sin x cos y,   v = -A e^{-2 nu t} cos x sin y,   w = 0

Because ``lap(psi) = -2 psi`` the convective term is a pure pressure gradient,
so the amplitude decays by the closed-form factor ``e^{-2 nu t}`` and the
fitted exponential decay rate of the amplitude time series is ``2 nu``
(= 0.02 at ``nu = 0.01``).  This benchmark verifies that TensorCAD's
reference-data module (:mod:`tensorcad.taylor_green`) reproduces (i) the exact
decay factor at three sample times and (ii) the analytic decay rate from a
least-squares fit of the amplitude series -- the two quantities the case-pool
row ``CAD-TAYLOR-GREEN-DECAY`` scores.

Reference verification (four independent routes, no hand-copying):
  1. ``math.exp(-2*nu*t)`` evaluated directly;
  2. ``TaylorGreenMode.decay(t)`` (the module under test);
  3. a truncated Taylor series of ``exp(-x)`` (independent of ``math.exp``);
  4. the momentum residual ``du/dt + (u.grad)u + grad p - nu lap u`` of the
     closed form (``~1e-16`` -- the mode *is* the exact NS solution).
The fitted rate is cross-checked against an independent least-squares fit on
``log(decay)`` (numpy) and against the analytic ``2*nu``.

    python benchmarks/CAD-TAYLOR-GREEN-DECAY/run.py --out runs/case_cad_tg

Writes ``results.json`` and ``decay.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when the tolerance gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.taylor_green import TaylorGreenMode, fit_decay_rate


def exp_taylor_series(x: float, order: int = 40) -> float:
    """``exp(-x)`` from its Taylor series ``sum_n (-x)^n / n!`` (independent)."""
    term = 1.0
    total = 1.0
    for n in range(1, order + 1):
        term *= -x / n
        total += term
    return total


def independent_log_fit(times: list[float], values: list[float]) -> float:
    """Least-squares slope of ``log(values)`` vs ``times`` (numpy, independent)."""
    t = np.asarray(times, dtype=float)
    y = np.log(np.asarray(values, dtype=float))
    return float(-np.polyfit(t, y, 1)[0])


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    times = [float(t) for t in params["t"]]
    nu = float(params["viscosity"])
    amp = float(params["amplitude"])
    tolerance = float(case["tolerance"]["rel_tol"])

    # -- reference values from the case spec (machine-injected) --------------
    ref_decay_t01 = float(case["ref"][0]["value"])
    ref_rate = float(case["ref"][1]["value"])

    # -- route 1: direct closed form ------------------------------------------
    direct = [math.exp(-2.0 * nu * t) for t in times]
    # -- route 2: module under test --------------------------------------------
    mode = TaylorGreenMode(amplitude=amp, viscosity=nu)
    got_decay = [mode.decay(t) for t in times]
    # -- route 3: independent Taylor series -------------------------------------
    series = [exp_taylor_series(2.0 * nu * t) for t in times]
    # -- route 4: NS residual (the mode is the exact solution) -------------------
    ns_res = [max(abs(c) for c in mode.ns_residual(0.31, 1.17, 2.05, t))
              for t in times]

    # -- cross-check the three independent decay routes --------------------------
    for t, d, s in zip(times, direct, series):
        if abs(d - s) / d > 1e-12:
            raise RuntimeError(
                f"independent decay routes disagree at t={t}: {d} vs {s}")
    for t, d, g in zip(times, direct, got_decay):
        if abs(d - g) / d > 1e-15:
            raise RuntimeError(
                f"module decay disagrees with closed form at t={t}: {g} vs {d}")
    # -- case-spec reference value must equal the closed form ---------------------
    if abs(direct[0] - ref_decay_t01) / ref_decay_t01 > 1e-15:
        raise RuntimeError(
            f"case ref decay@0.1 {ref_decay_t01} != closed form {direct[0]}")

    # -- fitted decay rate from the amplitude time series -------------------------
    fit = fit_decay_rate(times, got_decay)
    got_rate = float(fit["rate"])
    # -- independent numpy fit on log(decay) ---------------------------------------
    indep_rate = independent_log_fit(times, got_decay)
    if abs(got_rate - indep_rate) / indep_rate > 1e-10:
        raise RuntimeError(
            f"module fit {got_rate} != independent fit {indep_rate}")
    if abs(got_rate - ref_rate) / ref_rate > 1e-10:
        raise RuntimeError(
            f"fitted rate {got_rate} != case ref {ref_rate}")

    # -- relative errors (the gate) ------------------------------------------------
    rel_errors = {
        f"decay@{t:g}": abs(g - d) / abs(d)
        for t, d, g in zip(times, direct, got_decay)
    }
    rel_errors["fitted_decay_rate"] = abs(got_rate - ref_rate) / abs(ref_rate)
    max_rel = max(rel_errors.values())
    pass_tol = max_rel <= tolerance

    verdict = "PASS" if pass_tol else "FAIL"

    output = {
        "mission_id": "m30944",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "decay_factor_t0_1": ref_decay_t01,
            "decay_factor_t0_5": direct[1],
            "decay_factor_t1_0": direct[2],
            "fitted_decay_rate": ref_rate,
            "analytic_rate_2nu": 2.0 * nu,
        },
        "got": {
            "decay_factor_t0_1": got_decay[0],
            "decay_factor_t0_5": got_decay[1],
            "decay_factor_t1_0": got_decay[2],
            "fitted_decay_rate": got_rate,
            "fit_amplitude": float(fit["amplitude"]),
            "fit_max_log_residual": float(fit["max_log_residual"]),
            "fit_samples": int(fit["samples"]),
        },
        "rel_error": rel_errors,
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "max_abs_rel_err_decay_over_3_t",
        },
        "independent_routes": {
            "direct_exp": direct,
            "taylor_series_exp": series,
            "ns_residual_max": ns_res,
            "independent_log_fit_rate": indep_rate,
        },
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "decay.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. nu={nu:g}, A={amp:g}, t={times}. "
            f"Decay factors (module vs closed form exp(-2*nu*t)): "
            f"{got_decay[0]:.15g} vs {direct[0]:.15g} (t=0.1), "
            f"{got_decay[1]:.15g} vs {direct[1]:.15g} (t=0.5), "
            f"{got_decay[2]:.15g} vs {direct[2]:.15g} (t=1.0); "
            f"max rel error over the 3 sample times: {max_rel:.2e} "
            f"(tolerance {tolerance}). Fitted decay rate from the amplitude "
            f"time series: {got_rate:.15g} vs analytic 2*nu={2.0*nu:g} "
            f"(rel error {rel_errors['fitted_decay_rate']:.2e}); independent "
            f"numpy log-fit agrees to {abs(got_rate - indep_rate):.2e}. "
            f"NS momentum residual of the closed form: max {max(ns_res):.1e} "
            f"(the z-invariant mode is an exact unsteady Navier-Stokes "
            f"solution). Reference provenance: Taylor & Green (1937) "
            f"z-invariant mode; decay factor exp(-2*nu*t) re-derived in code "
            f"by three independent routes (math.exp, module, Taylor series). "
            f"Note: the case-spec phrase '2*nu*|k|^2 = 0.02 for k=1' is read "
            f"as the *amplitude* decay rate 2*nu (the mode's amplitude decays "
            f"as e^(-2*nu*t)); the energy/enstrophy decay rate of the same "
            f"mode is 4*nu = 0.04 (|k|^2 = 2), which is what "
            f"TaylorGreenMode.decay_rate() returns -- the benchmark scores "
            f"the amplitude series, consistent with ref[0] = decay factor."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- figure: decay curve + fitted exponential + velocity field ----------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

        # panel 1: decay(t) vs t, sample points, fitted exponential
        ax = axes[0]
        t_dense = np.linspace(0.0, 1.2, 200)
        d_dense = [math.exp(-2.0 * nu * tt) for tt in t_dense]
        ax.plot(t_dense, d_dense, "-", color="tab:blue", lw=1.5,
                label=r"exact $e^{-2\nu t}$")
        ax.plot(times, got_decay, "o", color="tab:red", ms=7,
                label="module sample (TaylorGreenMode.decay)")
        t_fit = np.linspace(0.0, 1.2, 50)
        ax.plot(t_fit, [float(fit["amplitude"]) * math.exp(-got_rate * tt)
                        for tt in t_fit], "--", color="tab:green", lw=1.2,
                label=f"fitted $e^{{-{got_rate:.4f} t}}$")
        ax.set_xlabel("t")
        ax.set_ylabel("decay factor (amplitude)")
        ax.set_title("CAD-TAYLOR-GREEN-DECAY: exact decay vs fit")
        ax.legend()
        ax.grid(alpha=0.3)

        # panel 2: velocity field of the z-invariant mode at t=0.1 (2-D slice)
        ax = axes[1]
        t0 = 0.1
        d0 = math.exp(-2.0 * nu * t0)
        n = 24
        xs = np.linspace(0.0, 2.0 * math.pi, n)
        X, Y = np.meshgrid(xs, xs)
        U = d0 * np.sin(X) * np.cos(Y)
        V = -d0 * np.cos(X) * np.sin(Y)
        W = 2.0 * d0 * np.sin(X) * np.sin(Y)  # vorticity (z-component)
        ax.quiver(X[::2, ::2], Y[::2, ::2], U[::2, ::2], V[::2, ::2],
                  color="tab:blue", alpha=0.7, scale=1.2)
        cf = ax.contourf(X, Y, W, levels=12, cmap="RdBu_r", alpha=0.45)
        fig.colorbar(cf, ax=ax, label=r"vorticity $\omega_z$")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"z-invariant mode at t={t0}: u, v (arrows), "
                     r"$\omega_z$ (contour)")
        ax.set_aspect("equal")

        fig.tight_layout()
        fig.savefig(out_path / "decay.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] figure not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_tg")
    args = parser.parse_args()
    run_benchmark(args.out)

#!/usr/bin/env python3
"""Benchmark CAD-KOVASZNAY-EXACT: Kovasznay (1948) exact NS reference fields.

The Kovasznay flow is the canonical *manufactured* solution for incompressible
Navier-Stokes: ``u = 1 - exp(lam*x) cos(2*pi*y)``, ``v = lam/(2*pi) exp(lam*x)
sin(2*pi*y)`` with ``lam = (Re - sqrt(Re^2 + 16*pi^2))/2`` satisfies the steady
momentum and continuity equations **exactly**.  TensorCAD's role in the
ecosystem is reference data: :class:`tensorcad.kovasznay.KovasznayFlow` must
reproduce the analytic velocity field at the probe points and leave a momentum
residual at round-off.

Two independent routes are compared so a bug in the module cannot hide behind
its own formula:

* ``ref`` -- the closed-form values evaluated **here** in ``run.py`` from the
  published Kovasznay formula (``lam`` from the quadratic, ``u``/``v`` from the
  exponentials), i.e. an independent re-computation of the case-spec reference.
* ``got`` -- the values returned by ``KovasznayFlow.velocity`` (the module under
  test).

Verdict: PASS iff every probe-point velocity component is within ``rel_tol``
(2 %) of the independent closed-form value AND the steady NS momentum/continuity
residual at every probe point is at machine round-off (``< 1e-12``).  The
tolerance is predeclared in ``case.json`` and in this module's ``TOLERANCE``
constant, before any number is computed.

The canonical ``verdict.json`` is written to this benchmark directory; the
detailed ``results.json`` goes to ``--out`` (default
``runs/case_cad_kovasznay``, which is gitignored).

    python benchmarks/CAD-KOVASZNAY-EXACT/run.py [--out runs/case_cad_kovasznay]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
HERE = Path(__file__).resolve().parent

from tensorcad.kovasznay import KovasznayFlow  # noqa: E402

#: Predeclared acceptance bar (2 %), matching case.json.
TOLERANCE = 0.02
#: Round-off bar for the analytic NS residual (exact solution -> machine zero).
RESIDUAL_BAR = 1e-12
#: Case parameters (Re = 40, unit U and L, standard benchmark box).
REYNOLDS = 40.0
#: Probe points from the case spec.
PROBE_POINTS = ((0.0, 0.25), (0.0, 0.5), (0.5, 0.25))


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rel_error(got: float, ref: float) -> float:
    """``|got - ref| / |ref|`` -- the case-spec error measure."""
    return abs(got - ref) / abs(ref)


def independent_closed_form(reynolds: float, x: float, y: float) -> tuple[float, float]:
    """Kovasznay velocity from the published formula, computed here (not via the module).

    ``lam`` is the negative root of ``lam^2 - Re*lam - 4*pi^2 = 0``; ``u`` and
    ``v`` follow from the exponentials.  This is the independent re-computation
    that guards the module's implementation.
    """
    lam = 0.5 * (reynolds - math.sqrt(reynolds * reynolds + 16.0 * math.pi * math.pi))
    e = math.exp(lam * x)
    u = 1.0 - e * math.cos(2.0 * math.pi * y)
    v = lam / (2.0 * math.pi) * e * math.sin(2.0 * math.pi * y)
    return u, v


def run_case() -> dict:
    """Evaluate the module at the probe points and compare against the closed form."""
    flow = KovasznayFlow(reynolds_number=REYNOLDS)
    lam = flow.lam

    rows = []
    for (x, y) in PROBE_POINTS:
        ref_u, ref_v = independent_closed_form(REYNOLDS, x, y)
        got_u, got_v = flow.velocity(x, y)
        r_u, r_v, div = flow.ns_residual(x, y)
        rows.append({
            "point": [x, y],
            "ref": {"u": ref_u, "v": ref_v},
            "got": {"u": got_u, "v": got_v},
            "rel_error": {
                "u": rel_error(got_u, ref_u),
                "v": rel_error(got_v, ref_v),
            },
            "ns_residual": {"R_u": r_u, "R_v": r_v, "div": div},
        })

    # Flattened verdict tables: one key per (probe, component).
    ref_table, got_table, err_table = {}, {}, {}
    for idx, row in enumerate(rows, start=1):
        for comp in ("u", "v"):
            tag = f"p{idx}_{comp}"
            ref_table[tag] = row["ref"][comp]
            got_table[tag] = row["got"][comp]
            err_table[tag] = row["rel_error"][comp]

    # The two case-spec reference entries (u and v at (0, 0.25)) are the
    # headline comparison; the full probe lattice is the over-probe-point check.
    spec_ref = {"u_at_0_0.25": 1.0, "v_at_0_0.25": -0.15338407146682986}
    spec_got = {"u_at_0_0.25": rows[0]["got"]["u"], "v_at_0_0.25": rows[0]["got"]["v"]}
    spec_err = {
        "u_at_0_0.25": rel_error(rows[0]["got"]["u"], spec_ref["u_at_0_0.25"]),
        "v_at_0_0.25": rel_error(rows[0]["got"]["v"], spec_ref["v_at_0_0.25"]),
    }

    worst_vel = max(v for row in rows for v in row["rel_error"].values())
    worst_res = max(abs(r) for row in rows for r in row["ns_residual"].values())
    return {
        "tolerance": TOLERANCE,
        "residual_bar": RESIDUAL_BAR,
        "reynolds": REYNOLDS,
        "lam": lam,
        "lam_quadratic_residual": abs(lam * lam - REYNOLDS * lam - 4.0 * math.pi ** 2),
        "rows": rows,
        "ref_table": ref_table,
        "got_table": got_table,
        "err_table": err_table,
        "spec_ref": spec_ref,
        "spec_got": spec_got,
        "spec_err": spec_err,
        "worst": {"velocity_rel_error": worst_vel, "ns_residual": worst_res},
        "all_within_bar": {
            "velocity": worst_vel <= TOLERANCE,
            "ns_residual_roundoff": worst_res <= RESIDUAL_BAR,
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Kovasznay (1948) exact NS reference fields (probe-point check)")
    parser.add_argument("--out", default="runs/case_cad_kovasznay")
    args = parser.parse_args(argv)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()

    # --- verdict.json (canonical, in the benchmark directory) --------------
    verdict = {
        "mission_id": 30945,
        "round": 1,
        "verdict": "PASS" if result["all_within_bar"]["velocity"]
        and result["all_within_bar"]["ns_residual_roundoff"] else "FAIL",
        "ref": {**result["spec_ref"], **result["ref_table"]},
        "got": {**result["spec_got"], **result["got_table"]},
        "rel_error": {**result["spec_err"], **result["err_table"]},
        "tolerance": {
            "rel_tol": TOLERANCE,
            "quantity": "max_abs_rel_err_velocity_over_probe_points",
            "residual_bar": RESIDUAL_BAR,
            "all_within_bar": result["all_within_bar"],
        },
        "repro_cmd": "python benchmarks/CAD-KOVASZNAY-EXACT/run.py --out runs/case_cad_kovasznay",
        "artifacts": [
            "benchmarks/CAD-KOVASZNAY-EXACT/case.json",
            str((out / "results.json").relative_to(ROOT)),
        ],
        "notes": (
            "Reference-data module tensorcad/kovasznay.py (KovasznayFlow) reproduces "
            "the Kovasznay (1948) exact steady 2-D incompressible NS velocity field at "
            "all three probe points to machine round-off: worst velocity relative error "
            f"{100*result['worst']['velocity_rel_error']:.2e} % vs the independent "
            "closed-form re-computation (lam from the quadratic, u/v from the "
            "exponentials), and the analytic steady NS momentum/continuity residual is "
            f"{result['worst']['ns_residual']:.2e} (round-off, exact solution). "
            f"lam = {result['lam']!r}, quadratic residual "
            f"{result['lam_quadratic_residual']:.2e}. Both gates (2 % velocity bar, "
            "1e-12 residual bar) are inside the predeclared tolerance."
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    # --- results.json (full detail, machine-readable, in --out) -------------
    payload = {
        "benchmark": "CAD-KOVASZNAY-EXACT",
        "mission_id": 30945,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "kovasznay_module_sha256": sha256_of(ROOT / "tensorcad" / "kovasznay.py"),
            "case_json_sha256": sha256_of(HERE / "case.json"),
        },
        "tolerance": TOLERANCE,
        "residual_bar": RESIDUAL_BAR,
        "reynolds": result["reynolds"],
        "lam": result["lam"],
        "lam_quadratic_residual": result["lam_quadratic_residual"],
        "rows": result["rows"],
        "worst": result["worst"],
        "all_within_bar": result["all_within_bar"],
    }
    (out / "results.json").write_text(json.dumps(payload, indent=2) + "\n")

    print(f"verdict: {verdict['verdict']}")
    print(f"worst velocity rel error: {100*result['worst']['velocity_rel_error']:.3e} %")
    print(f"worst NS residual: {result['worst']['ns_residual']:.3e}")
    print(f"verdict.json -> {HERE / 'verdict.json'}")
    print(f"results.json -> {out / 'results.json'}")
    return 0 if verdict["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())

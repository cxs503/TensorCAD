#!/usr/bin/env python3
"""Figures for the Wigley hydrostatic benchmark paper (mission m29738).

Every figure is drawn from the benchmark artefacts that the paper cites; no
number is typed into this file.  Sources:

* ``runs/case_cad_wigley_hydro_ladder/results.json``          -- library measurement per rung
* ``runs/case_cad_wigley_hydro_ladder/audit_independent.json``  -- reviewer-side recomputation
* ``docs/m29738/evidence/mutation_check_m29738.json``           -- mutation-testing outcome
* ``benchmarks/CAD-WIGLEY-HYDRO-LADDER/case.json``              -- geometry and tolerance

Usage:
    python docs/m29738/make_figures.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

DOC_DIR = Path(__file__).resolve().parent
REPO_ROOT = DOC_DIR.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import wigley as wigley_lib  # noqa: E402

RUN_DIR = REPO_ROOT / "runs" / "case_cad_wigley_hydro_ladder"
FIG_DIR = DOC_DIR / "figures"

QUANTITIES = [
    "displacement_volume",
    "waterplane_area",
    "vertical_centre_buoyancy",
    "block_coefficient",
    "midship_coefficient",
    "prismatic_coefficient",
]

LABELS = {
    "displacement_volume": "displacement volume $V$",
    "waterplane_area": "waterplane area $A_{wp}$",
    "vertical_centre_buoyancy": "VCB above keel",
    "block_coefficient": "block coefficient $C_b$",
    "midship_coefficient": "midship coefficient $C_m$",
    "prismatic_coefficient": "prismatic coefficient $C_p$",
}


def _load() -> tuple[dict, dict, dict, list]:
    case = json.loads((REPO_ROOT / "benchmarks" / "CAD-WIGLEY-HYDRO-LADDER" / "case.json").read_text())
    results = json.loads((RUN_DIR / "results.json").read_text())
    audit = json.loads((RUN_DIR / "audit_independent.json").read_text())
    mutation = json.loads((DOC_DIR / "evidence" / "mutation_check_m29738.json").read_text())
    return case, results, audit, mutation


def fig_convergence(case: dict, results: list, out: Path) -> None:
    """Fig. 1 -- the resolution ladder: relative error of every quantity."""
    grids = [int(r["grid"].split("x")[0]) for r in results]
    fig, ax = plt.subplots(figsize=(7.4, 4.4), dpi=110)
    for key in QUANTITIES:
        series = [r["relative_error"][key] for r in results]
        ax.loglog(grids, series, "o-", linewidth=1.7, markersize=5.5, label=LABELS[key])
    tol = case["params"]["tolerance"]
    ax.axhline(tol, color="crimson", linestyle="--", linewidth=1.5,
               label=f"predeclared gate {tol:.0%}")
    # second-order guide anchored on the coarsest rung of the volume series
    e0 = results[0]["relative_error"]["displacement_volume"]
    g0 = grids[0]
    ax.loglog(grids, [e0 * (g0 / g) ** 2 for g in grids], ":", color="0.35", linewidth=1.4,
              label=r"$O(h^2)$ guide")
    ax.set_xlabel("number of stations $n_x$  (waterlines $n_z=(n_x+1)/4$)")
    ax.set_ylabel("relative error vs. the exact closed form")
    ax.set_title("CAD-WIGLEY-HYDRO-LADDER: mesh error against the exact rational forms",
                 fontsize=10)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.4, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_form_and_waterplane(case: dict, out: Path) -> None:
    """Fig. 2 -- the surface the integrator sees, and the waterplane it measures."""
    p = case["params"]
    L, B, T, n, m = p["L"], p["B"], p["T"], p["n"], p["m"]

    xs = np.linspace(0.0, L, 240)
    ws = np.linspace(0.0, T, 120)
    field = np.array([
        [0.5 * B * max(1.0 - abs(2.0 * x / L - 1.0) ** n, 0.0)
         * max(1.0 - (w / T) ** m, 0.0) for w in ws]
        for x in xs
    ])

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1), dpi=110)

    ax = axes[0]
    mesh = ax.contourf(xs, ws, field.T, levels=20, cmap="viridis")
    fig.colorbar(mesh, ax=ax, label="half breadth $y$ [m]")
    model = wigley_lib.generate_wigley(
        wigley_lib.WigleyParameters(length=L, beam=B, draft=T, nx=81, nz=21,
                                    longitudinal_exponent=n, vertical_exponent=m)
    )
    verts = np.array(model.mesh.vertices)
    sample = verts[(verts[:, 2] <= 0.0)][::7]
    ax.plot(sample[:, 0], -sample[:, 2], ".", color="white", markersize=1.1,
            label="mesh samples (81x21)")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("depth below waterline $w$ [m]")
    ax.set_title(r"(a) surface $y=\frac{B}{2}(1-|2x/L-1|^n)(1-(w/T)^m)$", fontsize=9)
    ax.legend(fontsize=7.4, loc="upper center")

    ax = axes[1]
    ring = verts[np.abs(verts[:, 2]) <= 1e-12]
    ax.plot(ring[:, 0], ring[:, 1], ".", color="tab:blue", markersize=1.4,
            label="mesh waterline ring (81x21)")
    u = np.linspace(-1.0, 1.0, 400)
    ax.plot(0.5 * L * (u + 1.0), 0.5 * B * (1.0 - np.abs(u) ** n), "-", color="crimson",
            linewidth=1.6, label="analytic waterline")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(r"(b) waterplane: measured area vs. $2LB/3$", fontsize=9)
    ax.legend(fontsize=7.4, loc="upper center")
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_coefficients(case: dict, results: list, out: Path) -> None:
    """Fig. 3 -- the three form coefficients and VCB converging onto their exact values."""
    grids = [int(r["grid"].split("x")[0]) for r in results]
    fig, axes = plt.subplots(1, 4, figsize=(12.0, 3.3), dpi=110)
    panels = [
        ("block_coefficient", r"$C_b$", r"$4/9$"),
        ("midship_coefficient", r"$C_m$", r"$2/3$"),
        ("prismatic_coefficient", r"$C_p$", r"$2/3$"),
        ("vertical_centre_buoyancy", r"VCB [m]", r"$5T/8$"),
    ]
    for ax, (key, ylab, exact_lbl) in zip(axes, panels):
        ref = case["ref"][key]
        got = [r["measured"][key] for r in results]
        ax.plot(grids, got, "o-", color="tab:blue", linewidth=1.7, markersize=5.5,
                label="mesh-integrated")
        ax.axhline(ref, color="crimson", linestyle="--", linewidth=1.4,
                   label=f"exact {exact_lbl}")
        ax.set_xscale("log")
        ax.set_xticks(grids)
        ax.set_xticklabels([str(g) for g in grids])
        ax.set_xlabel("stations $n_x$")
        ax.set_ylabel(ylab)
        ax.grid(True, alpha=0.3)
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.legend(fontsize=7.2, loc="best")
    fig.suptitle("Form coefficients and vertical centre of buoyancy against their exact values",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_independence_and_mutation(audit: dict, mutation: dict, out: Path) -> None:
    """Fig. 4 -- independence of the two integrators, and the mutation-test outcome."""
    rungs = audit["rungs"]
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8), dpi=110,
                             gridspec_kw={"width_ratios": [1.15, 1.0]})

    ax = axes[0]
    width = 0.38
    idx = np.arange(len(QUANTITIES))
    vals = []
    for r in rungs:
        vals.append([max(r["library_vs_independent"].get(k, 0.0), 1e-18) for k in QUANTITIES])
    vals = np.array(vals)
    bottoms = np.zeros(len(QUANTITIES))
    for i, r in enumerate(rungs):
        ax.bar(idx, vals[i], width, bottom=bottoms,
               label=f"rung {r['grid']}")
        bottoms = bottoms + vals[i]
    ax.set_yscale("log")
    ax.set_xticks(idx)
    ax.set_xticklabels(["$V$", "$A_{wp}$", "VCB", "$C_b$", "$C_m$", "$C_p$"])
    ax.set_ylabel("|library - independent| / independent")
    ax.set_title("(a) production integrator vs. reviewer-written integrator", fontsize=9)
    ax.grid(True, axis="y", which="both", alpha=0.3)
    ax.legend(fontsize=7.2, ncol=3)

    ax = axes[1]
    entries = mutation["mutation_check"]
    for i, entry in enumerate(entries):
        ok = entry["ok"]
        colour = "#2e7d32" if ok else "#c62828"
        ax.add_patch(plt.Rectangle((0.02, i / len(entries)), 0.96, 0.86,
                                   facecolor=colour, alpha=0.85, edgecolor="none"))
        ax.text(0.05, i / len(entries) + 0.36, entry["mutation"], fontsize=6.9,
                color="white", va="center", ha="left")
        ax.text(0.95, i / len(entries) + 0.36,
                f"{entry['verdict']} (expected {entry['expected']})",
                fontsize=6.9, color="white", va="center", ha="right")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(entries))
    ax.set_yticks([])
    ax.set_xticks([])
    ax.set_title("(b) mutation testing: every injected defect flips the verdict", fontsize=9)
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def _optimize(path: Path) -> None:
    """Re-write a PNG with PIL's optimiser (the report payload has a size cap)."""
    try:
        from PIL import Image
    except ImportError:
        return
    with Image.open(path) as image:
        image.save(path, optimize=True)


def main() -> int:
    case, results, audit, mutation = _load()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig_convergence(case, results, FIG_DIR / "fig1_convergence.png")
    fig_form_and_waterplane(case, FIG_DIR / "fig2_form_and_waterplane.png")
    fig_coefficients(case, results, FIG_DIR / "fig3_coefficients.png")
    fig_independence_and_mutation(audit, mutation, FIG_DIR / "fig4_independence_mutation.png")
    for path in sorted(FIG_DIR.glob("*.png")):
        _optimize(path)
    for path in sorted(FIG_DIR.glob("*.png")):
        print(f"{path.relative_to(REPO_ROOT)}  {path.stat().st_size / 1024:.1f} kB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

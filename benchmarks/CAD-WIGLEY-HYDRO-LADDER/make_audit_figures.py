"""Figures for the CAD-WIGLEY-HYDRO-LADDER independent review (mission 29688).

Two figures:

* ``convergence_ladder.png`` -- the relative error of every pinned quantity
  against the resolution ladder, with the declared 2 % tolerance drawn in;
* ``surface_and_waterplane.png`` -- the analytic half-breadth field with the
  81x21 mesh samples on top of it, and the waterplane outline of the mesh
  against the analytic waterline, i.e. what the integrator actually saw.

Usage:
    python benchmarks/CAD-WIGLEY-HYDRO-LADDER/make_audit_figures.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import wigley as wigley_lib  # noqa: E402

FIG_DIR = REPO_ROOT / "docs" / "m29688" / "figures"

LABELS = {
    "displacement_volume": "displacement volume",
    "waterplane_area": "waterplane area",
    "vertical_centre_buoyancy": "VCB above keel",
    "block_coefficient": "block coefficient Cb",
    "midship_coefficient": "midship coefficient Cm",
    "prismatic_coefficient": "prismatic coefficient Cp",
}


def convergence_figure(audit: dict, out: Path) -> None:
    rungs = audit["rungs"]
    grids = [int(r["grid"].split("x")[0]) for r in rungs]
    fig, ax = plt.subplots(figsize=(7.6, 4.6), dpi=100)
    for key, label in LABELS.items():
        series = [r["rel_error_independent"][key] for r in rungs]
        ax.loglog(grids, series, "o-", linewidth=1.6, markersize=5, label=label)
    tol = audit["tolerance"]
    ax.axhline(tol, color="crimson", linestyle="--", linewidth=1.4,
               label=f"declared tolerance {tol:.0%}")
    ax.set_xlabel("stations $n_x$ (waterlines $n_z = (n_x+1)/4$)")
    ax.set_ylabel("relative error vs the exact closed form")
    ax.set_title("CAD-WIGLEY-HYDRO-LADDER: mesh error vs the exact rational forms\n"
                 "(independent recomputation, mission 29688)", fontsize=10)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def surface_figure(case: dict, out: Path) -> None:
    params = case["params"]
    L, B, T = params["L"], params["B"], params["T"]
    n, m = params["n"], params["m"]

    xs = np.linspace(0.0, L, 240)
    ws = np.linspace(0.0, T, 120)
    field = np.array([
        [0.5 * B * max(1.0 - abs(2.0 * x / L - 1.0) ** n, 0.0)
         * max(1.0 - (w / T) ** m, 0.0) for w in ws]
        for x in xs
    ])

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2), dpi=100)

    ax = axes[0]
    mesh = ax.contourf(xs, ws, field.T, levels=24, cmap="viridis")
    fig.colorbar(mesh, ax=ax, label="half breadth $y$ [m]")
    model = wigley_lib.generate_wigley(
        wigley_lib.WigleyParameters(length=L, beam=B, draft=T, nx=81, nz=21,
                                    longitudinal_exponent=n, vertical_exponent=m)
    )
    verts = np.array(model.mesh.vertices)
    sample = verts[(verts[:, 2] <= 0.0)][::7]
    ax.plot(sample[:, 0], -sample[:, 2], ".", color="white", markersize=1.2,
            label="mesh samples (81x21)")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("depth below waterline w [m]")
    ax.set_title("(a) analytic surface $y=(B/2)(1-|2x/L-1|^n)(1-(w/T)^m)$", fontsize=9)
    ax.legend(fontsize=7.5, loc="upper center")

    ax = axes[1]
    ring = verts[np.abs(verts[:, 2]) <= 1e-12]
    ax.plot(ring[:, 0], ring[:, 1], ".", color="tab:blue", markersize=1.5,
            label="mesh waterline ring (321x81)")
    u = np.linspace(-1.0, 1.0, 400)
    ax.plot(0.5 * L * (u + 1.0), 0.5 * B * (1.0 - np.abs(u) ** n), "-", color="crimson",
            linewidth=1.6, label="analytic waterline")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("(b) waterplane: measured area vs $2LB/3$ = 10.000 m$^2$", fontsize=9)
    ax.legend(fontsize=7.5, loc="upper center")
    ax.grid(True, alpha=0.3)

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
    case = json.loads((BENCH_DIR / "case.json").read_text())
    audit_path = REPO_ROOT / "runs" / "case_cad_wigley_hydro_ladder" / "audit_independent.json"
    audit = json.loads(audit_path.read_text())
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    convergence_figure(audit, FIG_DIR / "convergence_ladder.png")
    surface_figure(case, FIG_DIR / "surface_and_waterplane.png")
    for path in sorted(FIG_DIR.glob("*.png")):
        _optimize(path)
    for path in sorted(FIG_DIR.glob("*.png")):
        print(f"{path}  {path.stat().st_size / 1024:.1f} kB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

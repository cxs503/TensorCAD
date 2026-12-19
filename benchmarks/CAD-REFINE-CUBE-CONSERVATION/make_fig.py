#!/usr/bin/env python3
"""Figures for CAD-REFINE-CUBE-CONSERVATION (mission 33472).

Reads runs/CAD-REFINE-CUBE-CONSERVATION/results.json (numbers are injected, not
transcribed) and writes refine_cube_conservation.png next to it:

  panel A: triangle/vertex count and max edge length vs target edge length
           (log-log, shows the resolution ladder actually built the mesh);
  panel B: |got - ref| for volume, area and centroid shift at each rung
           against the 1e-12 gate (all zero -> plotted at the 1e-17 display
           floor and labelled "exact 0.0"), plus the instrument floor;
  panel C: sensitivity probe -- vertex displaced by eps, measured |dV|, |dA|
           (log-log) proving the metric reacts to a non-neutral edit.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="runs/CAD-REFINE-CUBE-CONSERVATION/results.json")
    ap.add_argument("--out", default="runs/CAD-REFINE-CUBE-CONSERVATION/refine_cube_conservation.png")
    args = ap.parse_args()

    results = json.loads(Path(args.results).read_text())
    rungs = results["rungs"]
    targets = [r["target_edge_length_m"] for r in rungs]
    faces = [r["got"]["faces"] for r in rungs]
    verts = [r["got"]["vertices"] for r in rungs]
    max_edges = [r["got"]["max_edge"] for r in rungs]
    gate = results["tolerance"]["rel_tol"] if "tolerance" in results else 1e-12

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    ax = axes[0]
    ax.loglog(targets, faces, "o-", label="triangles")
    ax.loglog(targets, verts, "s--", label="vertices")
    ax.loglog(targets, max_edges, "^-", label="max edge (m)")
    ax.plot(targets, [1.0 / t for t in targets], ":", color="gray", label="1/t guide")
    for t, f in zip(targets, faces):
        ax.annotate(f"{f}", (t, f), textcoords="offset points", xytext=(4, 4), fontsize=8)
    ax.set_xlabel("target edge length (m)")
    ax.set_ylabel("count / length")
    ax.set_title("A: resolution ladder (input 12 faces)")
    ax.invert_xaxis()
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    floor_display = 1e-17
    vol_err = [max(r["rel_error"]["cube_volume"], floor_display) for r in rungs]
    area_err = [max(r["rel_error"]["cube_surface_area"], floor_display) for r in rungs]
    shift_err = [max(r["rel_error"]["centroid_shift"], floor_display) for r in rungs]
    x = range(len(targets))
    ax.semilogy(list(x), vol_err, "o-", label="volume rel err (exact 0.0)")
    ax.semilogy(list(x), area_err, "s--", label="area rel err (exact 0.0)")
    ax.semilogy(list(x), shift_err, "^:", label="centroid shift m (exact 0.0)")
    ax.axhline(gate, color="r", linestyle="--", label=f"gate {gate:.0e}")
    ax.axhline(floor_display, color="gray", linestyle=":", label="display floor 1e-17")
    ax.set_xticks(list(x))
    ax.set_xticklabels([f"h={t} m" for t in targets])
    ax.set_ylabel("error")
    ax.set_ylim(5e-18, 1e-10)
    ax.set_title("B: conservation vs gate (all errors 0.0)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7, loc="center right")

    ax = axes[2]
    probe = results["diagnostics"]["sensitivity_probe"]
    eps = [p["eps_m"] for p in probe]
    dv = [p["delta_volume"] for p in probe]
    da = [p["delta_area"] for p in probe]
    dc = [p["centroid_shift"] for p in probe]
    ax.loglog(eps, dv, "o-", label="|dV| (m^3)")
    ax.loglog(eps, [max(v, 1e-20) for v in da], "s--", label="|dA| (m^2)")
    ax.loglog(eps, dc, "^:", label="centroid shift (m)")
    ax.set_xlabel("vertex displacement eps (m)")
    ax.set_ylabel("measured change")
    ax.set_title("C: sensitivity probe on finest rung")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    fig.suptitle(
        f"CAD-REFINE-CUBE-CONSERVATION (m{results['mission_id']}): verdict {results['verdict']}",
        fontsize=11,
    )
    fig.tight_layout()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()

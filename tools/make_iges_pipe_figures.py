"""Generate the report figures for GAP-CAD-T1-IGES-PIPE (m30212) from the run evidence.

Every number plotted is read back from the evidence JSONs the runs just produced -- nothing
is hand-copied.  Produces three PNGs under the given out-dir:

* fig1_convergence.png   -- volume error (%) vs tessellation density (benchmark sweep)
* fig2_real_iges.png     -- wall-clock + core-gate verdicts for the 3 real publisher files
* fig3_gold_roundtrip.png-- DTMB5415 gold round trip: imported mesh surface + section deviation

Reproduce (from the repository root)::

    python tools/make_iges_pipe_figures.py --evidence runs/gap_t1_iges \
        --real runs/gap_t1_iges_real --out-dir artifacts/m30212
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def _load(path: Path) -> dict | None:
    if not path.exists():
        return None
    return json.loads(path.read_text())


def fig_convergence(ev: dict, out: Path) -> bool:
    sweep = ev.get("convergence", {})
    if not sweep:
        return False
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, series in sweep.items():
        xs, ys = [], []
        for row in series:
            if "error_pct" in row and row.get("watertight"):
                xs.append(row["u_samples"])
                ys.append(row["error_pct"])
        if xs:
            ax.plot(xs, ys, marker="o", label=name)
    ax.set_xscale("log")
    ax.set_xlabel("u_samples (tessellation density)")
    ax.set_ylabel("volume error vs quadrature reference [%]")
    ax.set_title("IGES import: discretisation error vs density")
    ax.axhline(3.0, color="red", ls="--", lw=1, label="3% acceptance")
    ax.axhline(-3.0, color="red", ls="--", lw=1)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return True


def fig_real_iges(real: dict, out: Path) -> bool:
    files = real.get("files", {})
    names = [n for n in ("KCS", "KVLCC2", "ONRT") if n in files and "skipped" not in files[n]]
    if not names:
        return False
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))
    wall = [files[n].get("wallclock_seconds") or 0 for n in names]
    colors = ["tab:green" if (files[n].get("within_wallclock_budget")) else "tab:red" for n in names]
    ax1.bar(names, wall, color=colors)
    ax1.axhline(120.0, color="k", ls="--", lw=1, label="120 s budget")
    ax1.set_ylabel("wall-clock [s]")
    ax1.set_title("Real publisher IGES import time")
    ax1.legend()
    gates = ["G1_all_faces_read", "G2_trim_on_surface", "G5_positive_volume"]
    width = 0.8 / len(gates)
    positions = list(range(len(names)))
    for i, g in enumerate(gates):
        vals = [1.0 if files[n].get("gates", {}).get(g) else 0.0 for n in names]
        ax2.bar([pos + (i - 1) * width for pos in positions], vals, width=width,
                label=g.split("_")[0])
    ax2.set_xticks(positions)
    ax2.set_xticklabels(names)
    ax2.set_ylim(0, 1.4)
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["FAIL", "PASS"])
    ax2.set_title("Core gates (half-breadth models)")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return True


def fig_gold(gold: dict, out: Path) -> bool:
    file = gold.get("file", {})
    if not file:
        return False
    dev = file.get("deviation_vs_gold", {})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))
    metrics = ["ref_volume_gold_stl", "got_volume_mesh"]
    vals = [file.get(m) for m in metrics]
    ax1.bar(["gold STL\n(reference)", "imported mesh"], vals, color=["tab:blue", "tab:orange"])
    ax1.set_ylabel("volume [m$^3$]")
    ax1.set_title(f"DTMB5415 volume (error {file.get('volume_error_pct', float('nan')):.2f}%)")
    for i, v in enumerate(vals):
        if v is not None:
            ax1.text(i, v, f"{v:.1f}", ha="center", va="bottom", fontsize=9)
    if dev.get("mean") is not None:
        ax2.bar(["mean", "max"], [dev["mean"], dev["max"]], color=["tab:green", "tab:red"])
        ax2.set_ylabel("section deviation [m]")
        ax2.set_title(f"imported vs gold sections ({dev.get('pct_L', float('nan')):.2f}% L mean)")
    ax1.grid(True, axis="y", alpha=0.3)
    ax2.grid(True, axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--evidence", default="runs/gap_t1_iges")
    parser.add_argument("--real", default="runs/gap_t1_iges_real")
    parser.add_argument("--out-dir", default="artifacts/m30212")
    args = parser.parse_args(argv)

    out = ROOT / args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    ev = _load(ROOT / args.evidence / "evidence.json") or {}
    real = _load(ROOT / args.real / "real_iges_summary.json") or {}
    gold = _load(ROOT / args.evidence / "DTMB5415_gold_evidence.json") or {}

    made = []
    if fig_convergence(ev, out / "fig1_convergence.png"):
        made.append("fig1_convergence.png")
    if fig_real_iges(real, out / "fig2_real_iges.png"):
        made.append("fig2_real_iges.png")
    if fig_gold(gold, out / "fig3_gold_roundtrip.png"):
        made.append("fig3_gold_roundtrip.png")
    print(json.dumps({"figures": [str(out / m) for m in made]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

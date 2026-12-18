#!/usr/bin/env python3
"""Run the unified surface-area convergence ladder and emit surface_ladder.json."""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

# Ensure the repo root is on sys.path so `tensorcad` can be imported.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tensorcad.surface_ladder import surface_ladder, SURFACE_GEOMETRIES


def _serialize_row(row) -> dict:
    """Convert a SurfaceLadderRow dataclass to a JSON-serialisable dict."""
    d = row.__dict__.copy()
    # Replace NaN with null for JSON compatibility
    for k, v in d.items():
        if isinstance(v, float) and math.isnan(v):
            d[k] = None
    return d


def main():
    # Run the full ladder for all four geometries
    ladder = surface_ladder(SURFACE_GEOMETRIES)

    # Build the output structure
    output = {
        "metadata": {
            "title": "TensorCAD Unified Surface-Area Convergence Ladder",
            "geometries": list(SURFACE_GEOMETRIES),
            "specs": [
                {
                    "geometry": spec.geometry,
                    "params": spec.params,
                    "anchor_formula": spec.anchor_formula,
                    "anchor_scope": spec.anchor_scope,
                    "levels": [
                        {
                            "index": lv.index,
                            "label": lv.label,
                            "refinement": lv.refinement,
                            "h_model": lv.h_model if not math.isnan(lv.h_model) else None,
                            "kwargs": lv.kwargs,
                            "asymptotic": lv.asymptotic,
                            "note": lv.note,
                        }
                        for lv in spec.levels
                    ],
                }
                for spec in ladder.specs
            ],
        },
        "rows": [_serialize_row(row) for row in ladder.rows],
        "summaries": [
            {
                "geometry": s.geometry,
                "levels": s.levels,
                "smooth": s.smooth,
                "observed_order": s.observed_order if not math.isnan(s.observed_order) else None,
                "observed_order_global_h": s.observed_order_global_h if not math.isnan(s.observed_order_global_h) else None,
                "global_h_degenerate": s.global_h_degenerate,
                "finest_area_total_rel_error": s.finest_area_total_rel_error,
                "finest_area_lateral_rel_error": s.finest_area_lateral_rel_error,
                "monotonic": s.monotonic,
                "reference_spread": s.reference_spread,
                "notes": s.notes,
            }
            for s in ladder.summaries
        ],
    }

    # Compute sha256 of the JSON content
    json_str = json.dumps(output, indent=2, sort_keys=True)
    sha256 = hashlib.sha256(json_str.encode("utf-8")).hexdigest()
    output["sha256"] = sha256

    # Write to file
    out_path = Path(__file__).parent / "surface_ladder.json"
    out_path.write_text(json_str + "\n", encoding="utf-8")
    print(f"Written to {out_path}")
    print(f"SHA256: {sha256}")

    # Print summary for verification
    print("\n=== Verification Summary ===")
    for s in ladder.summaries:
        print(f"\n{ s.geometry}:")
        print(f"  Smooth: {s.smooth}")
        print(f"  Observed Order (model h): {s.observed_order:.4f}")
        print(f"  Finest Total Rel Error: {s.finest_area_total_rel_error:.6%}")
        print(f"  Finest Lateral Rel Error: {s.finest_area_lateral_rel_error:.6%}")
        print(f"  Monotonic: {s.monotonic}")
        print(f"  Global H Degenerate: {s.global_h_degenerate}")
        if s.notes:
            for note in s.notes:
                print(f"  Note: {note}")

    # Check criteria
    print("\n=== Criteria Check ===")
    all_pass = True
    for s in ladder.summaries:
        err_pass = abs(s.finest_area_total_rel_error) <= 0.03
        order_pass = s.observed_order >= 1.5 if math.isfinite(s.observed_order) else False
        status = "PASS" if (err_pass and order_pass) else "FAIL"
        if status == "FAIL":
            all_pass = False
        print(f"{s.geometry}: Error={abs(s.finest_area_total_rel_error):.4%} (<=3%? {err_pass}), "
              f"Order={s.observed_order:.4f} (>=1.5? {order_pass}) => {status}")

    if all_pass:
        print("\nAll criteria PASSED.")
    else:
        print("\nSome criteria FAILED. See details above.")

    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())

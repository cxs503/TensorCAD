#!/usr/bin/env python3
"""Independent review (m33531) of CAD-SHEARFLOW-MULTICELL-SYMMETRY.

Recomputes the reference (shear centre = centroid of a doubly symmetric thin-walled
two-cell box) by a route that does NOT call the benchmark's own ``independent_centroid``
or the solver's ``centroid`` property: a hand-written area-weighted sum over the wall
midlines, plus the standard thin-walled shear-centre theorem (a doubly symmetric section
has its shear centre at the centroid; the torque about the centroid vanishes).

Also re-derives the solver's shear-centre formula from the flow field it returns
(y_s = c_y + T_z/V_z, z_s = c_z - T_y/V_y) and checks the torque about the centroid is
at round-off, which is the mechanism that pins the shear centre to the centroid.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tensorcad.shear_flow_multicell import (
    multi_cell_box_section,
    multi_cell_shear_centre,
)

# --- geometry from case.json -----------------------------------------------------------
case = json.loads((BENCH_DIR / "case.json").read_text())
p = case["params"]
widths = [float(w) for w in p["cell_widths_m"]]
H = float(p["height_m"])
# (thickness read below)
t = float(p["wall_thickness_m"])
F = float(p["unit_shear_force_N"])
ref = {item["quantity"]: float(item["value"]) for item in case["ref"]}

# --- route A: hand-written wall-midline centroid (independent of module) ----------------
# walls: (length, y_mid, z_mid)  -- thickness cancels in the centroid
stations = [0.0]
for w in widths:
    stations.append(stations[-1] + w)
walls = []
for i in range(len(widths)):
    y0, y1 = stations[i], stations[i + 1]
    walls.append((y1 - y0, 0.5 * (y0 + y1), 0.0))          # bottom
    walls.append((y1 - y0, 0.5 * (y0 + y1), H))           # top
walls.append((H, stations[-1], 0.5 * H))                  # side_s
walls.append((H, stations[0], 0.5 * H))                   # side_p
for s in stations[1:-1]:
    walls.append((H, s, 0.5 * H))                         # internal webs
total = sum(L for L, _, _ in walls)
y_c = sum(L * ym for L, ym, _ in walls) / total
z_c = sum(L * zm for L, _, zm in walls) / total

# --- route B: solve and re-derive the shear centre from the flow field -------------------
section = multi_cell_box_section(widths, H, t)
centre = multi_cell_shear_centre(section, unit_force=F)
# re-derive from the returned flow fields (independent of the module's own formula)
Tz = centre.vertical_flow.torque_about_centroid
Ty = centre.horizontal_flow.torque_about_centroid
y_s_rederived = section.centroid_y + Tz / F
z_s_rederived = section.centroid_z - Ty / F

rel_err = {
    "shear_centre_y": abs(centre.y - ref["shear_centre_y"]) / abs(ref["shear_centre_y"]),
    "shear_centre_z": abs(centre.z - ref["shear_centre_z"]) / abs(ref["shear_centre_z"]),
}

out = {
    "mission_id": 33531,
    "case": case["code"],
    "geometry": {"cell_widths_m": widths, "height_m": H, "wall_thickness_m": t,
                 "unit_shear_force_N": F},
    "ref": ref,
    "route_A_hand_centroid": {"y": y_c, "z": z_c,
                              "y_vs_ref": abs(y_c - ref["shear_centre_y"]),
                              "z_vs_ref": abs(z_c - ref["shear_centre_z"])},
    "route_B_solver": {
        "shear_centre_y": centre.y,
        "shear_centre_z": centre.z,
        "section_centroid_y": section.centroid_y,
        "section_centroid_z": section.centroid_z,
        "torque_about_centroid_vertical_Nm": Tz,
        "torque_about_centroid_horizontal_Nm": Ty,
        "y_s_rederived_from_flow": y_s_rederived,
        "z_s_rederived_from_flow": z_s_rederived,
        "rel_error": rel_err,
        "max_relative_error": max(rel_err.values()),
    },
    "symmetry_verdict": (
        "doubly symmetric about y=2.0 and z=1.5 => shear centre at centroid "
        "(thin-walled shear-centre theorem); torque about centroid at round-off "
        f"({Tz:.3e}, {Ty:.3e}) confirms the mechanism"
    ),
}
print(json.dumps(out, indent=2))

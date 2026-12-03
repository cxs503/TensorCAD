#!/usr/bin/env python3
"""INDEPENDENT hydrostatics of the DTMB 5415 baseline hull, computed directly from the
raw published point cloud (column 0 of the Zenodo .mat), NOT via the parametric surrogate.

Purpose: validate the README-derived reference particulars against the *actual* published
geometry, with a separate code path from tensorcad.dtmb5415.hydrostatics.

Method (own implementation):
  * reshape the 2250-point baseline cloud into the documented structured grid
    (2 patches x 25 girth x 45 station), girth runs deck-edge -> centreline;
  * order stations monotonically along +x (transom -> seam -> stem);
  * per station: close the starboard half-section on the centreline, clip to z <= waterline
    (Sutherland-Hodgman), shoelace area + waterline half-breadth;
  * trapezoidal integration in x, mirrored x2 for the full hull.
"""
import json
import sys

import numpy as np
import scipy.io as sio

MAT = "/root/ship-data-official/dtmb5415/DTMB5415-database.mat"
LPP_M = 142.0
LAMBDA = LPP_M / 5.720
WL = 0.248 * LAMBDA  # design draft, README model-scale T scaled to full size

print("loading baseline column 0 ...", flush=True)
m = sio.loadmat(MAT, squeeze_me=True,
                variable_names=["xMatrix", "yMatrix", "zMatrix"])
x = np.asarray(m["xMatrix"][:, 0], dtype=np.float64)
y = np.asarray(m["yMatrix"][:, 0], dtype=np.float64)
z = np.asarray(m["zMatrix"][:, 0], dtype=np.float64)
cloud = np.stack([x, y, z], axis=1)
print("cloud shape", cloud.shape, "bbox x", x.min(), x.max(),
      "y", y.min(), y.max(), "z", z.min(), z.max())

# --- reshape to structured grid (documented flattening order) ----------------
NG, NS, NP = 25, 45, 2
blk = cloud.reshape(NP * NG, NS, 3)
grid = np.stack([blk[0::2], blk[1::2]], axis=0)   # (patch, girth, station, 3)
# sanity: girth must end on the centreline
print("max |y| at last girth row (should be ~0):",
      float(np.abs(grid[:, -1, :, 1]).max()))

# --- order stations monotonically along +x -----------------------------------
# both patches run with x descending in station index; reverse each and go
# aft (stern->midship) then fore (midship->bow).  Determine which patch is which
# from the data (stern patch has the smaller x).
xmean = grid[:, :, :, 0].mean(axis=1)   # (patch, station)
patch_stern = int(np.argmin(xmean.min(axis=1)))
patch_bow = 1 - patch_stern
print("stern patch idx", patch_stern, "x range",
      float(xmean[patch_stern].min()), float(xmean[patch_stern].max()))
print("bow   patch idx", patch_bow, "x range",
      float(xmean[patch_bow].min()), float(xmean[patch_bow].max()))

sa = np.arange(NS - 1, -1, -1)
xs = np.concatenate([xmean[patch_stern][sa], xmean[patch_bow][sa]])
ys = np.concatenate([grid[patch_stern][:, sa, 1].T, grid[patch_bow][:, sa, 1].T], axis=0)
zs = np.concatenate([grid[patch_stern][:, sa, 2].T, grid[patch_bow][:, sa, 2].T], axis=0)
print("n stations", xs.size, "x monotone increasing:", bool(np.all(np.diff(xs) > 0)))
print("station span (x[-1]-x[0]):", float(xs[-1] - xs[0]))


def clip_half_section(ysec, zsec, wl):
    """Area below wl and half-breadth at wl for one starboard half-section.

    Half-section contour: deck edge (j=0) -> centreline keel (j=NG-1), closed on the
    centreline by a straight chord back to the deck-edge z.  Own shoelace + clip.
    """
    yy = np.concatenate([ysec, [0.0]])
    zz = np.concatenate([zsec, [zsec[0]]])
    n = yy.size
    out = []
    y_wl = 0.0
    for i in range(n):
        cx, cz = yy[i], zz[i]
        nx, nz = yy[(i + 1) % n], zz[(i + 1) % n]
        cin = cz <= wl
        nin = nz <= wl
        if cin:
            out.append((cx, cz))
        if cin != nin:
            t = (wl - cz) / (nz - cz)
            px, pz = cx + t * (nx - cx), wl
            out.append((px, pz))
            y_wl = max(y_wl, px)
    if len(out) < 3:
        return 0.0, 0.0
    pts = np.asarray(out)
    a = 0.5 * abs(np.sum(pts[:, 0] * np.roll(pts[:, 1], -1)
                         - np.roll(pts[:, 0], -1) * pts[:, 1]))
    return float(a), float(y_wl)


areas = np.zeros(xs.size)
ywl = np.zeros(xs.size)
for s in range(xs.size):
    areas[s], ywl[s] = clip_half_section(ys[s], zs[s], WL)

dx = np.diff(xs)
vol = float(2.0 * np.sum(0.5 * (areas[:-1] + areas[1:]) * dx))
awp = float(2.0 * np.sum(0.5 * (ywl[:-1] + ywl[1:]) * dx))
beam = float(2.0 * ywl.max())
length = float(xs[-1] - xs[0])
cb = vol / (length * beam * WL)

# reference (README model-scale table x lambda)
ref_vol = 0.549 * 1000.0 / 998.5 * LAMBDA ** 3
ref_beam = 0.760 * LAMBDA
ref_cb = ref_vol / (LPP_M * ref_beam * WL)

res = {
    "waterline_z_m": WL,
    "scale_lambda": LAMBDA,
    "independent_from_raw_cloud": {
        "length_stations_m": length,
        "beam_waterline_m": beam,
        "draft_m": WL,
        "displacement_volume_m3": vol,
        "cb": cb,
        "waterplane_area_m2": awp,
    },
    "reference_readme_scaled": {
        "Lpp_m": LPP_M,
        "beam_m": ref_beam,
        "draft_m": WL,
        "displacement_volume_m3": ref_vol,
        "cb": ref_cb,
    },
    "rel_error_vs_reference": {
        "length": abs(length - LPP_M) / LPP_M,
        "beam": abs(beam - ref_beam) / ref_beam,
        "draft": 0.0,
        "volume": abs(vol - ref_vol) / ref_vol,
        "cb": abs(cb - ref_cb) / ref_cb,
    },
}
print(json.dumps(res, indent=2))
with open("/root/tp-agent/work/m29828/work/independent_hydro_m29828.json", "w") as f:
    json.dump(res, f, indent=2)

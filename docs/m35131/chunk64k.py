#!/usr/bin/env python3
"""Chunked driver for the N=64001 direct-2D volume rung (each call < 120 s).

Usage: python3 chunk64k.py <row_start> <row_end> <out.npy>
Computes the per-row v-integrals of the direct (non-separated) volume
integrand for s' rows [row_start, row_end) and stores them.
"""
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
import tensorcad.pc6 as pc6  # noqa: E402

case_params = dict(
    length=200.0, beam=24.0, draft=11.0, stem_rake=8.0, transom_ratio=0.88,
    bilge_ratio=0.95, bilge_height=0.08, flare=0.15, aft_exponent=1.1,
    fore_exponent=0.22, midship_fraction=0.62,
)
params = pc6.PC6Parameters(**case_params)
L, B, T = params.length, params.beam, params.draft
rake = params.stem_rake
keel_x = L - rake


def g(s):
    s = np.asarray(s, dtype=float)
    out = np.empty_like(s)
    mid, aft, fore, t0 = params.midship_fraction, params.aft_exponent, params.fore_exponent, params.transom_ratio
    m = s <= 0.0
    out[m] = t0
    m = s >= 1.0
    out[m] = 0.0
    m = (s > 0.0) & (s < mid)
    out[m] = t0 + (1.0 - t0) * (s[m] / mid) ** aft
    m = (s >= mid) & (s < 1.0)
    out[m] = (1.0 - (s[m] - mid) / (1.0 - mid)) ** fore
    return out


def sec(u):
    u = np.asarray(u, dtype=float)
    ub, flat, flare = params.bilge_height, params.bilge_ratio, params.flare
    base = np.where(u <= 0.0, flat,
                    np.where(u >= ub, 1.0,
                             flat + (1.0 - flat) * np.sqrt(np.clip(u, 0.0, None) / ub)))
    return base * (1.0 + flare * u ** 3) / (1.0 + flare)


N = 64001
row_start, row_end, out_path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
s1 = np.linspace(0.0, 1.0, N)
v1 = np.linspace(0.0, 1.0, N)
vv = v1 ** 2
sec_vv = sec(vv)
xstem_vv = (keel_x + rake * vv) * (2.0 * v1)
rows = np.empty(row_end - row_start)
for k, i in enumerate(range(row_start, row_end)):
    rows[k] = np.trapezoid(g(s1[i]) * sec_vv * xstem_vv, v1)
np.save(out_path, rows)
print(f"rows {row_start}..{row_end} done, {rows.shape}")

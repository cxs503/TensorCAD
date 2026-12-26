"""Validate the section CSV and the two projected sensitivities using real weights."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
import torch

if __package__:
    from .run import thickness
    from .section import export, load_weights, raw_section, section, table
else:
    from run import thickness
    from section import export, load_weights, raw_section, section, table


def verify(weights, output):
    info = export(weights, output)
    model = load_weights(weights)
    base = table(model)
    with output.open(newline="") as handle:
        rows = csv.reader(handle)
        if next(rows) != ["x", "y", "dydz", "dydt"]:
            raise ValueError("unexpected CSV header")
        readback = torch.tensor([[float(v) for v in row] for row in rows], dtype=torch.float64)
    torch.testing.assert_close(readback, base, atol=0, rtol=0)
    x, y, _, _ = base.T
    t0 = x.new_tensor(0.12)
    ref = thickness(x, t0)
    unblended = (x <= 0.1) | (x >= 0.9)
    torch.testing.assert_close(y[unblended], ref[unblended], atol=1e-15, rtol=0)
    drift = float((y - ref).abs().max())
    if not 1e-6 < drift < 0.006:
        raise ValueError("missing learned residual or excessive drift")
    fine = table(model, n=4097)
    linear = np.interp(fine[:, 0].numpy(), x.numpy(), y.numpy())
    fine_error = float(np.max(np.abs(linear - fine[:, 1].numpy())))
    area_error = abs(float(2 * torch.trapezoid(fine[:, 1], fine[:, 0])) - info["area"])
    if not fine_error < 1e-4 or not area_error < 1e-6:
        raise ValueError("exported polyline differs from the refined section")
    area = x.new_tensor(info["area"])
    controls = [(0.12, 0.0), (0.11, -0.4), (0.13, 0.4)]
    report = []
    for t, z in controls:
        _, half, dz, dt = table(model, t, z).T

        def evaluate(s, w):
            return section(model, x, x.new_tensor(s), x.new_tensor(w), area).detach()

        eps = 1e-5
        diff_t = (evaluate(t + eps, z) - evaluate(t - eps, z)) / (2 * eps)
        diff_z = (evaluate(t, z + eps) - evaluate(t, z - eps)) / (2 * eps)
        err_t = float((diff_t - dt).abs().max())
        err_z = float((diff_z - dz).abs().max())
        if not err_t < 2e-6 or not err_z < 1e-9:
            raise ValueError("finite difference disagreement")
        if dt.abs().max() < 1e-5 or dz.abs().max() < 1e-5:
            raise ValueError("inactive design variable")
        report.append(
            {
                "t": t,
                "z": z,
                "max_dt_error": err_t,
                "max_dz_error": err_z,
                "area_error": abs(float(2 * torch.trapezoid(half, x) - area)),
            }
        )
    endpoints = []
    for z in (-0.65, 0.65):
        _, half, _, dt = table(model, 0.12, z).T
        upper = section(model, x, t0 + eps, x.new_tensor(z), area).detach()
        lower = section(model, x, t0 - eps, x.new_tensor(z), area).detach()
        err_t = float(((upper - lower) / (2 * eps) - dt).abs().max())
        if not err_t < 2e-6:
            raise ValueError("thickness derivative at redistribution bound")
        endpoints.append(
            {
                "t": 0.12,
                "z": z,
                "max_dt_error": err_t,
                "area": float(2 * torch.trapezoid(half, x)),
                "max_full_thickness": float(2 * half.max()),
                "max_thickness_location": float(x[half.argmax()]),
                "min_interior_half_width": float(half[1:-1].min()),
            }
        )
    for t in (0.08, 0.16):
        for z in (-0.65, 0.65):
            table(model, t, z)
    for t, z in ((math.nan, 0), (0.079, 0), (0.161, 0), (0.12, -0.651), (0.12, 0.651)):
        try:
            table(model, t, z)
        except ValueError:
            continue
        raise ValueError("invalid design accepted")
    _, raw_dt = torch.autograd.functional.jvp(lambda s: raw_section(model, x, s), t0, t0.new_tensor(1.0))
    return {
        **info,
        "max_reference_drift_chord": drift,
        "max_linear_interpolation_error_chord": fine_error,
        "area_difference_4097_samples": area_error,
        "raw_area_derivative_t": float(2 * torch.trapezoid(raw_dt, x)),
        "derivative_checks": report,
        "redistribution_bounds": endpoints,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    evidence = verify(args.weights, args.output)
    text = json.dumps(evidence, indent=2, allow_nan=False)
    args.output.with_suffix(".verification.json").write_text(text + "\n")
    print(text)

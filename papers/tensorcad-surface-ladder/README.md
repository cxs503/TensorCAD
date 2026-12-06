# TensorCAD unified surface-area ladder (mission 30391)

Subject: `tensorcad-surface-ladder`, research-plan task 1.
Scope: **surface area** of four analytic solids, meshed in TensorCAD, measured
from triangles and compared against the closed forms.

This directory is the *paper-line* artifact of the task.  Every number quoted
in the progress report is read from `data/surface_ladder.json` at report time;
nothing here is transcribed by hand.

## What is measured

| solid | mesh family | closed form used as the anchor |
|---|---|---|
| sphere, r = 1.0 m | inscribed icosphere, subdivision 0..5 | `4*pi*r**2` (total) |
| torus, R = 2.0 m, r = 0.5 m | parametric grid, `nu = nv = 16..256` | `4*pi**2*R*r` (total, Pappus first theorem) |
| cylinder, r = 1.0 m, h = 2.0 m | inscribed prism + fan caps, `n_radial = 16..256` | `2*pi*r*h` (lateral), total adds `2*pi*r**2` |
| cone, r = 1.0 m, h = 2.0 m | inscribed pyramid + fan base, `n_radial = 16..256` | `pi*r*l` (lateral), total adds `pi*r**2` |

The table has one row per solid and level: measured area (total and lateral),
the relative error against the matching closed form, the observed order and
the face count.

## Method in one paragraph

Each solid is meshed by TensorCAD's own generators
(`tensorcad.mesh_xval.icosphere / cylinder / cone / torus`), the area is
summed over the triangles, and the sum is compared with a closed form that is
*evaluated in code*.  The observed order is the slope of `log|error|` against
`log h` over the ladder, read off the **characteristic refinement length**
`h` of the rung, not from a global mesh statistic: the cone's apex-to-rim
edges never refine, so a global mean edge length is meaningless there and
the report says so instead of quoting a number nobody should use.  The
reference value is recomputed by four independent routes (closed form,
Gauss-Legendre quadrature of the exact area element, SymPy exact symbolic
integration, mpmath at 50 digits) and the spread between them is reported.

## Files

| file | role |
|---|---|
| `run.py` | one-click reproduction: writes `data/surface_ladder.json` and the three figures |
| `independent_check.py` | rebuilds the meshes, the areas (Heron formula) and the references **without importing TensorCAD**, and compares them with the artifact |
| `verify_reproduction.py` | runs `run.py` twice and compares the SHA-256 of the artifact |
| `publish_report.py` | builds the progress report from this artifact and posts it to the platform |
| `data/surface_ladder.json` | the unified table, the reference validation, the anchor reconciliation and the criterion verdicts |
| `data/independent_check.json` | the outcome of the independent cross-check |
| `data/reproduction_check.json` | the three digests proving bit-identical reproduction |
| `data/environment.json` | interpreter and library versions (kept out of the main artifact so the artifact stays portable) |
| `figures/convergence.png` | error against `h` for the four solids, with the slope-2 guide and the mission gate |
| `figures/deficit_field.png` | the discretisation field (distance from each facet centroid to the exact analytic surface) on the four meshes |
| `figures/anchor_reconciliation.png` | finest-level error against the gates, and the task anchors against the exact total/lateral areas |

## Reproduction

```bash
python papers/tensorcad-surface-ladder/run.py              # artifact + figures
python papers/tensorcad-surface-ladder/independent_check.py # cross-check, no tensorcad import
python papers/tensorcad-surface-ladder/verify_reproduction.py # bit-for-bit check
python papers/tensorcad-surface-ladder/publish_report.py      # publish the report
python -m pytest tests/test_surface_ladder.py -q            # the claims as tests
```

The capability itself lives in the library, not in this directory:
`tensorcad/surface_ladder.py`.

## Published report

Report id **28244** (mission 30391), posted 2026-12-05; the platform's
readback check (`POST /tensor/reports/28244/readback`) returns `ok: true`
with identical digests for the markdown, the figures and the mission id.
The exact bytes that were sent are kept in `data/report_payload.json`
(ignored by git because of the base64 figures) and the server's answer in
`data/report_response.json`.

## The one thing a reader must not miss

The task's anchor list mixes total and lateral areas, and states
`8*pi**2*R*r` for the torus.  Pappus's first theorem gives `4*pi**2*R*r` for
the surface of a torus (generating circumference `2*pi*r` times the distance
the centroid travels `2*pi*R`), so the stated torus anchor is exactly twice
the value it is meant to anchor.  The artifact therefore reports **both**:
the closed-form ladder (which passes every gate) and an anchor
reconciliation block that quantifies the difference instead of hiding it
behind a comparison that would fail for a reason unrelated to the mesher.

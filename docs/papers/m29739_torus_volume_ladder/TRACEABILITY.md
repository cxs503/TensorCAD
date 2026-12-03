# Traceability manifest — every paper value -> source in report #26905

All values below were parsed programmatically by `gen_paper.py` from
`evidence/report_26905.json` (API snapshot of platform report
#26905) and cross-checked against the in-repo full-precision
verdict `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.

| Paper value | Value | Source (report #26905) |
|---|---|---|
| R (major radius) | 2 m | parameter table, row 'Major radius R' |
| r (minor radius) | 1 m | parameter table, row 'Minor radius r' |
| reference volume | 39.47841760435743 m³ | parameter table, row '参考体积' (= 4π²) |
| tolerance | 0.02 | parameter table, row '容差 (rel)' |
| rung 1 grid | 64×32 | results table, row 1 |
| rung 1 triangles | 4096 | results table, row 1 |
| rung 1 volume (divergence) | 39.16225632254800 m³ | results table, row 1 |
| rung 1 volume (centroid-tet) | 39.16225632254800 m³ | results table, row 1 |
| rung 1 rel. error | -0.8008% | results table, row 1 |
| rung 1 abs. rel. error | 0.8008% | results table, row 1 |
| rung 2 grid | 128×64 | results table, row 2 |
| rung 2 triangles | 16384 | results table, row 2 |
| rung 2 volume (divergence) | 39.39920380064300 m³ | results table, row 2 |
| rung 2 volume (centroid-tet) | 39.39920380064300 m³ | results table, row 2 |
| rung 2 rel. error | -0.2007% | results table, row 2 |
| rung 2 abs. rel. error | 0.2007% | results table, row 2 |
| rung 3 grid | 256×128 | results table, row 3 |
| rung 3 triangles | 65536 | results table, row 3 |
| rung 3 volume (divergence) | 39.45860329494900 m³ | results table, row 3 |
| rung 3 volume (centroid-tet) | 39.45860329494900 m³ | results table, row 3 |
| rung 3 rel. error | -0.0502% | results table, row 3 |
| rung 3 abs. rel. error | 0.0502% | results table, row 3 |
| observed convergence order | 1.9996 | '观测收敛阶' line |
| monotonicity | true | '单调性' line |
| route difference | 1e-15 | 'route_difference ~…' line |
| wall time | 0.5 s | '本地运行 ~… s' line |

Cross-check: ref volume, 3×2 rung volumes, 3 rel. errors, observed order, monotonicity all agree with verdict.json within rounding

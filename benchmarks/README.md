# TensorCAD Benchmarks

Formal benchmark cases in this repository. Each case directory holds
`case.json` (parameters + reference), `spec.json` (TensorBench contract:
benchmark/workload/metrics/acceptance), `run.py` (one-click runner writing
`result.json` + `verdict.json`), `README.md` (problem/params/ref-vs-got/
reproduction/limitations) and `audit.json` (independent-verification evidence).
All cases are **PASS** as of the recorded mission; every number in a README is
read from the case's own `verdict.json` (zero hand-transcription).

| code | physics | reference source | tolerance | status |
|---|---|---|---|---|
| CAD-WIGLEY-HYDRO-LADDER | Wigley (n=m=2) mesh-integrated hydrostatics (V, Awp, VCB, Cb/Cm/Cp) vs exact rational closed forms on a 3-rung grid ladder | hand-derived closed forms in `tensorcad/wigley.py` docstring (4LBT/9, 2LB/3, 5T/8, 4/9, 2/3, 2/3); pinned by `tests/test_wigley.py`; independently re-derived by reviewer quadrature (m29688) | rel_tol 0.02 (max abs rel err @ 321×81) | PASS (m29692) |
| CAD-STABILITY-KM-GM-LADDER | initial stability KM = KB + BM (BM = I_T/∇) of a box (exact), a hemisphere (32×64) and a sine-taper hull on a 3-rung grid ladder vs analytic closed forms (box GM = 4/15, hemisphere KM = R, hull GM = 0.315360 m) | closed forms in `docs/stability.md` §The box/§The hemisphere/§The hull (box worst rel err 2.2e-16, hemisphere KM_T = 0.999699, hull GM_T = 0.3177 m @ 81×25); pinned by `tests/test_stability.py`; independently re-derived in the harness (Beta-integral I_T, KB = 0.6T) | rel_tol 0.02 (max abs rel err @ finest rung) | PASS (m30551) |
| CAD-WIGLEY-WP-INERTIA-LADDER | Wigley (n=m=2) mesh-integrated waterplane inertia (I_T = 4·L·B³/105, I_L = B·L³/30) vs exact rational closed forms on a 3-rung grid ladder (second-moment family; sets BM = I/∇) | hand-derived closed forms in `tensorcad/wigley.py` (Beta-integral K(n) for I_T, 1/3−1/(n+3) for I_L); independently re-derived by composite-Simpson quadrature of the analytic half-breadth (m30815) | rel_tol 0.02 (max abs rel err @ 321×81) | PASS (m30815) |
| CAD-SPHERE-VOLUME-LADDER | sphere mesh-integrated volume vs analytic `(4/3)πr³` on a 3-rung resolution ladder | analytic sphere volume `V=(4/3)πr³` at r=1.0; cross-check `tensorcad/analytic_solids.py` | rel_tol 0.02 | PASS (m29655) |
| CAD-CYLINDER-SURFACE-LADDER | cylinder mesh-integrated surface area vs analytic `2*pi*r*h + 2*pi*r^2` (=6*pi) on a 3-rung resolution ladder (rim-edge regime: the two circular side-cap junctions) | `tensorcad/mesh_volume.py::analytic_cylinder_area` (evaluated in code); independently re-derived by four closed-form routes + OSS trimesh cross-check (m30364) | rel_tol 0.02 (abs rel err @ 128×32) | PASS (m30364) |
| CAD-FILLET-CIRCLE-LIMIT | fillet of a square section (side 2r) to its circle limit (r = r_max, the bubble test): exact area/perimeter/second-moment vs the textbook circle closed form (A = pi*r^2, P = 2*pi*r, I_u = pi*r^4/4) | textbook circle closed forms evaluated in code; pinned by `tests/test_fillet.py::test_the_circle_limit`; independently re-derived in `docs/fillet_independent_verification.md` (R1 hand closed form, R2 brute-force midpoint integration, R4 Richardson limit) + this case's `audit_independent_check.py` | rel_tol 1e-9 (max abs rel err over area/perimeter/second_moment_u; exact-oracle case, errors ~1e-16) | PASS (m31546) |
| CAD-TORUS-VOLUME-LADDER | torus mesh-integrated volume vs Pappus closed form on a 3-rung resolution ladder | Pappus centroid theorem `V=2π²Rr²` at R=2.0, r=1.0 (=4π²) | rel_tol 0.02 | PASS (m29654) |
| CAD-CURVATURE-TORUS | discrete mean curvature of a torus vs exact principal-curvature closed forms | do Carmo 1976 Sec. 4-2 closed forms; `tensorcad.high_order_geometry.TorusSurface` | rel_tol 0.02 | PASS (m28968) |
| CAD-S60-MESH-CLOSEDFORM-LADDER | Series 60 (Cb=0.70) mesh-integrated displacement volume & midship section area vs analytic closed form on a 3-rung ladder | `tensorcad.series60` analytic closed form | rel_tol 0.02 | PASS (m28967) |
| CAD-S60-VCB-LCB-LADDER | Series 60 (Cb=0.70) mesh-integrated vertical & longitudinal centre of buoyancy (VCB above keel, LCB) vs analytic closed forms (VCB/T=(m+1)/(2m+1), LCB=L/2 by fore/aft symmetry) on a 3-rung ladder | `tensorcad/series60.py` analytic_vcb_above_keel + analytic_series60_hydrostatics (same-source closed forms, pinned by tests/test_series60.py) | rel_tol 0.02 (max abs rel err @ 321×81) | PASS (m29819) |
| CAD-S60-PARENTS-TODD1951 | Series 60 five-Cb parent forms vs published Todd 1951 coefficient table (Cb/Cm/Cp/Cwp/LCB) | Todd (1951) Series 60 parent-form particulars, `docs/data/series60_published_parents.json` | rel_tol 0.03 (25 comparisons) | PASS (m28985) |
| CAD-DTMB5415-PRINCIPALS | DTMB 5415 parametric reconstruction (v=0 reference hull) vs published README principal particulars (Lpp/B/T/displacement/Cb) at full scale | Zenodo DTMB 5415 design-space dataset README (Serani et al.), model-scale table scaled by lambda=142/5.720; `tensorcad.dtmb5415.readme_reference()` | rel_tol 0.03 (max abs rel err over 5 particulars, predeclared `README_PARTICULARS_TOLERANCE`) | PASS (m29821) |
| CAD-BOXGZ-ALLREGIMES | box-girder section modulus across all load regimes vs closed-form section properties | closed-form section properties (in-repo derivation) | — | PASS (m28970) |
| CAD-SUBOFF-VOXEL-VOLUME | SUBOFF bare-hull SDF voxel-grid volume (cell-centred signed-distance integration, `VoxelGrid.volume()` partial-fill) vs published DARPA SUBOFF displacement 0.699211 m^3 (Groves, Huang & Chang 1989, DTRC/SHD-1298-01) on a 3-rung grid ladder (109,13,13)/(218,26,26)/(436,52,52) | published displacement, `docs/suboff.md` offset-table row + `docs/voxel_export.md`; independently re-derived by offset-table quadrature `suboff_reference_geometry()` (0.699210785 m^3, 3.07e-7) | rel_tol 0.02 (max abs rel err over 3 rungs) + monotone | PASS (m30938) |
| CAD-SUBOFF-FULL-VOLUME | SUBOFF full configuration (AFF-1 bare hull + AFF-8 sail + four stern fins, min-union via `SuboffFullField`) SDF voxel-grid volume (`VoxelGrid.volume()` partial-fill) vs the closed-form union volume 0.70754064 m^3 on a 2-rung anisotropic ladder (218,26,38)/(436,52,76) -- the partial-overlap union regime the bare-hull cases do not cover | 'Volumes: quadrature over the sections' table, `docs/suboff_appendages.md` (hull 0.69921079 + sail outside hull 0.00423434 + fins outside hull 0.00409551; Groves, Huang & Chang 1989, DTRC/SHD-1298-01); independently re-derived in the runner by `suboff_appendage_volumes()` (0.7075406378 m^3, rel 3.1e-9, self-convergence 6.0e-5) | rel_tol 0.02 (max abs rel err over 2 rungs; monotone reported as diagnostic) | PASS (m35251) |
| CAD-SUBOFF-WETTED | SUBOFF bare-hull mesh-integrated wetted surface area vs published experimental 5.998 m^2 (Groves, Huang & Chang 1989, DTRC/SHD-1298-01) on the examples/suboff default-resolution ladder (coarse (109,13,13), fine (218,26,26)) | published experimental wetted area, `docs/suboff.md`; analytic offset-table cross-check `suboff_reference_geometry()` (5.988264 m^2, -0.162 %); independently re-derived by surface-of-revolution quadrature (m30661) | rel_tol 0.02 (wetted_surface_area @ fine default rung) | PASS (m30661) |

| CAD-ICECHANNEL-VOLUME-CONSERVATION | mitered ice-channel corridor (great-circle centreline, walls offset width/2, mitered at turns; 250 m x 11 m x ~1061.79 km) closed-mesh signed volume vs 2-D plan volume - conservation across two independent integration paths (3-D divergence theorem vs 2-D shoelace planar quadrature) | 2-D plan (polygon-area x depth) integration of the mitered corridor, `tensorcad/icechannel.py::channel_measurements -> volume_from_plan_m3` (evaluated in code); second 2-D route = mitered plan formula `plan_length x width x depth` | rel_tol 1e-06 (mesh vs plan rel err 3.21e-13; plan-route agreement 4.6e-14) | PASS (m35147) |
| CAD-GAUSS-BONNET-MULTI-TOPO | discrete (polyhedral) Gauss-Bonnet: sum of vertex angle defects vs 2*pi*chi on sphere (chi=2), torus (chi=0) and Klein bottle (chi=0, non-orientable) | Borovik & Bolsinov (2013) polyhedral Gauss-Bonnet (orientability-free); van Oosterom & Strackee (1983) signed-solid-angle 4*pi anchor; chi from the classification of closed surfaces; pi recomputed by four independent routes | abs_tol 1e-6 (max abs err 2.2e-12; worst over a 4-rung resolution sweep 4.0e-12) | PASS (m31854) |

| CAD-SPHERE-CAP-VOLUME-AREA | spherical cap (R, h) mesh-integrated volume and curved surface area vs closed forms on a 3-rung [stations, segments] ladder (flat/curved base-junction regime) | closed forms `V=pi*h^2*(3R-h)/3` and `A_curved=2*pi*R*h` evaluated in code; independently re-derived by composite-Simpson / Gauss-Legendre quadrature and the complementary-cap identity (max spread 8.5e-16); `tensorcad/mesh_volume.py::analytic_spherical_cap_*` | rel_tol 0.02 (max abs rel err over volume and curved area @ 64×128) | PASS (m33013) |
| CAD-SPHERICAL-WEDGE-VOLUME-LADDER | spherical wedge (dihedral cut of a sphere, r=1, theta=pi/2) mesh-integrated volume and total surface area vs closed forms on a 3-rung [n_polar, n_dihedral] ladder (curved lune + two flat half-disk cut faces, both boundary types in one body) | closed forms `V=(2/3)*theta*r^3` and `A=2*theta*r^2+pi*r^2` evaluated in code; independently re-derived by composite-Simpson sector cross-sections / sphere-fraction identity (rel diff 0.0) and 2-D Gauss-Legendre of the exact surface element (rel diff 9.8e-15); `tensorcad/mesh_volume.py::analytic_spherical_wedge_*`, `tensorcad/mesh_xval.py::spherical_wedge` | rel_tol 0.02 (max abs rel err over volume and total area @ 48×32) + monotone | PASS (m35376) |

| CAD-DAMAGE-BOX-GZ-ORACLE | damaged box-barge GZ with a full-breadth 60%-permeable midships compartment vs exact piecewise-linear closed-form oracle at 13 heels (0–60 deg) | `tests/damage_gz_oracle.py::exact_damaged_arm` (no grid); design refs checked against fresh full-precision oracle evaluations | rel_tol 1e-9 (max abs rel err 3.27e-13) | PASS (m33313) |

## How to run a case

```bash
python benchmarks/<CODE>/run.py --out runs/case_<code>
```

Writes `result.json` (TensorBench benchmark-result schema v1.0.0) and
`results.json` into the output directory, and the committed `verdict.json` into
the case directory. Exits non-zero when a gate breaks.
| CAD-LOFT-SPHERE-EXACT | NURBS loft through the exact rational circles r(x)=sqrt(R^2-x^2) of a sphere (R=1, degree_u=3, arcs=4, poles as degenerate exact rings) on the station ladder [5,10,20,40]; surface area vs 4*pi*R^2 and max radial deviation | |P|-R | vs 0 | closed form 4*pi*R^2 (re-derived by composite Simpson on the surface-of-revolution integral, rel diff 1e-14); radial reference 0; independent area route by Pappus polyline revolution, `tensorcad/loft.py::loft_sections` | rel_tol 0.02 on surface_area (acceptance rung n=40) + abs_tol 0.02 m on max_radial_deviation | PASS (m35752) |

## Adding a case

1. `case.json` — parameters + reference (with `source`/`locator` provenance).
2. `spec.json` — TensorBench contract: `benchmark`/`workload`/`metrics`/
   `acceptance.criteria` (acceptance uses `rel_tol`; `rationale` cites the
   reference source).
3. `run.py` — one-click runner; writes `result.json` aligned with
   `schemas/benchmark-result.schema.json` required fields.
4. `README.md` — problem, parameter table, reference table with provenance,
   tolerance, ref-vs-got table, reproduction command, runtime, figure paths,
   limitations.
5. `audit.json` — independent-verification evidence (re-derivation, mutation
   check that the PASS gate is live).
6. Add a row to this index.

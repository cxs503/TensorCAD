# CAD-S60-PARENT-SCALE-INV

Series 60 five-parent similitude: coefficient invariance and volume/area scaling.

## Physics / decision

The five Todd 1951 Series 60 parent forms (Cb = 0.60..0.80) must obey **exact
geometric similitude** under uniform scaling of the base dimensions
(L, B, T) = (10, 1.5, 0.6) m:

* every dimensionless parent particular (Cb, Cm, Cp, Cwp, LCB/L) is invariant
  under the scale factor `s` (scale exponent 0);
* displacement volume obeys `V(s) = s^3 V(1)` (exponent 3);
* wetted surface area obeys `A(s) = s^2 A(1)` (exponent 2).

Predeclared bar: `rel_tol = 1e-10`, all 5 parents x 3 scales
(`s in {0.5, 1.0, 2.0}`), identical 161x41 grid.  The 1x parent is the
control; the absolute-table anchor (3 % gate) remains the sibling case
`CAD-S60-PARENTS-TODD1951`.

## Measurement channels

* **closed_form** — the resolved station law's analytic hydrostatics
  (`analytic_series60_hydrostatics`); exact by construction; used for the
  absolute displacement anchors `V = Cb*L*B*T`.
* **mesh** — coefficients/volume/area measured off the generated 161x41 loft
  (`model.hydrostatics`).  The s-scaled loft is the 1x loft with every
  coordinate multiplied by `s` (identical topology, 25918 triangles at every
  scale), so the *ratios* are the similitude metric; the absolute mesh
  discretisation error (e.g. V_mesh(1x) = 6.240820 m^3 vs 6.3 m^3 at Cb=0.70)
  is not the metric.

## Step-0 reference verification

The published table row Cb=0.80 lists Cm=0.99 alongside Cb=0.80 and Cp=0.805,
which violates the exact hull identity `Cb = Cp*Cm` (0.805*0.99 = 0.79695).
The table's own provenance block documents this self-consistency residual
("within 0.4 % of Cb").  The verified reference is therefore the identity
value `Cm = Cb/Cp = 0.80/0.805 = 0.9937888198757764`
(original 0.99 -> verified 0.9937888198757764; source:
`docs/data/series60_published_parents.json` row Cb=0.80 + hull identity).

## Reproduce

```
python benchmarks/CAD-S60-PARENT-SCALE-INV/run.py --out runs/CAD-S60-PARENT-SCALE-INV
```

Writes `runs/CAD-S60-PARENT-SCALE-INV/results.json` (full per-(parent, scale)
table, zero hand-copy) and
`runs/CAD-S60-PARENT-SCALE-INV/figures/s60_parent_scale_invariance.png`, and
overwrites `benchmarks/CAD-S60-PARENT-SCALE-INV/verdict.json`.
Exit code 0 = PASS, 1 = FAIL.  Deterministic; ~20 s CPU; no network.

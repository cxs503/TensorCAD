# PASS — CAD-DAMAGE-BOX-GZ-ORACLE

**Headline:** PASS - damaged box GZ matches the exact oracle at all 13 heels; max abs rel error 3.268e-13 <= 1.000e-09.

## 1. Case, physics, geometry and reference

The damaged righting arm GZ(phi) of a box hull with a full-breadth, 60%-permeable midships flooded compartment must match the exact closed-form oracle (piecewise-linear one-dimensional buoyancy integral, no grid) at every heel from 0 to 60 deg.

The test hull is a watertight rectangular barge. The flooded compartment is full-breadth and symmetric about midships, so the equilibrium trim is zero and the exact reference reduces to a one-dimensional buoyancy integral over transverse coordinate y. The reference is the repository's piecewise-linear closed-form oracle `tests/damage_gz_oracle.py::exact_damaged_arm`; it has no grid or refinement parameter.

| parameter | value | unit |
|---|---:|---:|
| length L | 10 | m |
| beam B | 2 | m |
| draft T | 0.8 | m |
| freeboard | 1 | m |
| displacement volume | 16 | m³ |
| KG | 0.5 | m |
| compartment x0..x1 | 4..6 | m |
| compartment z0..z1 | -0.8..0 | m |
| permeability μ | 0.6 | — |
| heel ladder | 0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60 | deg |
| wall-sided validity limit | 38.6598082541 | deg |

### Reference-value check

The design values are rounded decimals. Each was checked against a fresh full-precision oracle evaluation using the decimal precision actually supplied in `case.json`. The verdict uses the checked full-precision values.

| heel (deg) | design ref (m) | checked oracle (m) | abs diff (m) | rounding tol (m) | check |
|---:|---:|---:|---:|---:|:---:|
| 0 | 0 | 0 | 0 | 0.05 | ✅ |
| 10 | 0.0642429833 | 0.0642429832845618 | 1.54382e-11 | 5e-11 | ✅ |
| 20 | 0.1301944393 | 0.130194439314244 | 1.42438e-11 | 5e-11 | ✅ |
| 30 | 0.2081066415 | 0.208106641522615 | 2.26147e-11 | 5e-11 | ✅ |
| 40 | 0.3127716448 | 0.312771644772492 | 2.75076e-11 | 5e-11 | ✅ |
| 50 | 0.4215753223 | 0.42157532228601 | 1.39899e-11 | 5e-11 | ✅ |
| 60 | 0.46998558 | 0.469985583686107 | 3.68611e-09 | 5e-09 | ✅ |

## 2. Method and implementation

1. Build the watertight box mesh directly in the TensorCAD geometry convention (`x=[0,L]`, `y=[-B/2,B/2]`, `z=[-T,freeboard]`).
2. Construct `tensorcad.damage.Compartment` with the declared full-breadth midships bounds and permeability 0.6.
3. Call `tensorcad.damage.flooded_righting_arm_curve` at the 13 prescribed heels. Each point re-solves sinkage and longitudinal balance at constant displacement; the curve is not a rotation of the upright ship.
4. Evaluate `exact_damaged_arm` independently at the same heels and form `rel_error=|got-ref|/|ref|`. At the zero reference heel, the predeclared policy is absolute error because relative error is undefined.
5. Gate PASS on all reference checks, all equilibria converged, displaced-volume invariant, and maximum error ≤ 1e-09.

Route under test: `tensorcad.damage.flooded_righting_arm_curve`.
Reference: `tests/damage_gz_oracle.py::exact_damaged_arm`.
Environment: Python 3.11.6; Linux-6.6.52-1.7.lns23.loongarch64-loongarch64-with-glibc2.38.

## 3. Numerical results

| heel (deg) | ref GZ (m) | got GZ (m) | abs error (m) | rel error | ≤ tol? | converged? |
|---:|---:|---:|---:|---:|:---:|:---:|
| 0 | 0 | -2.26156542053273e-18 | 2.26157e-18 | 2.26157e-18 | ✅ | ✅ |
| 5 | 0.0324237931960016 | 0.0324237931960016 | 0 | 0 | ✅ | ✅ |
| 10 | 0.0642429832845618 | 0.0642429832845749 | 1.30451e-14 | 2.03059e-13 | ✅ | ✅ |
| 15 | 0.0963233615132806 | 0.0963233615133121 | 3.14748e-14 | 3.26762e-13 | ✅ | ✅ |
| 20 | 0.130194439314244 | 0.130194439314269 | 2.48412e-14 | 1.90801e-13 | ✅ | ✅ |
| 25 | 0.16697520411295 | 0.166975204112966 | 1.64591e-14 | 9.85719e-14 | ✅ | ✅ |
| 30 | 0.208106641522615 | 0.208106641522623 | 8.54872e-15 | 4.10785e-14 | ✅ | ✅ |
| 35 | 0.255660001086712 | 0.255660001086712 | 5.55112e-17 | 2.17129e-16 | ✅ | ✅ |
| 40 | 0.312771644772492 | 0.312771644772482 | 1.05471e-14 | 3.37215e-14 | ✅ | ✅ |
| 45 | 0.375917800385893 | 0.375917800385891 | 2.66454e-15 | 7.08808e-15 | ✅ | ✅ |
| 50 | 0.42157532228601 | 0.421575322286025 | 1.4877e-14 | 3.5289e-14 | ✅ | ✅ |
| 55 | 0.451694971968749 | 0.451694971968706 | 4.35763e-14 | 9.64727e-14 | ✅ | ✅ |
| 60 | 0.469985583686107 | 0.469985583686136 | 2.87548e-14 | 6.11823e-14 | ✅ | ✅ |

- Points compared: **13**.
- Maximum absolute GZ error: **4.35762537e-14 m**.
- Maximum absolute relative error: **3.26762088e-13** vs `rel_tol=1e-09`.
- Unconverged equilibria: **0**.
- Displaced-volume invariant: **PASS**.
- Main 13-point runtime: **0.0568534 s** on the control-plane CPU.

## 4. Figure

![Damaged box GZ vs exact oracle](../../runs/case_cad_damage_box_gz/damage_gz_comparison.png)

Panel A shows the box and flooded compartment. Panel B compares TensorCAD GZ with the exact oracle and the intact wall-sided baseline. Panel C shows the round-off-scale residual. Panel D shows the re-solved waterline and KB migration. A spatial CFD-style cloud map is not applicable: the benchmark quantity is a one-dimensional equilibrium curve, so state curves and a geometry schematic are the informative result image.

## 5. Convergence, sensitivity and limitations

### Panel-count sensitivity

| Gauss panels | max abs rel error | all converged |
|---:|---:|:---:|
| 4 | 3.26762088e-13 | ✅ |
| 8 | 3.26762088e-13 | ✅ |
| 12 | 3.26762088e-13 | ✅ |
| 16 | 3.26762088e-13 | ✅ |
| 24 | 3.26762088e-13 | ✅ |

### Dense heel sweep

A 1-degree sweep (61 points, 0–60 deg) gave maximum absolute relative error **2.22500898e-14**; all converged: **yes**.

### Permeability sensitivity

| permeability | max abs rel error | all converged |
|---:|---:|:---:|
| 0 | 1.00093834e-13 | ✅ |
| 0.3 | 3.34208916e-14 | ✅ |
| 0.6 | 3.26762088e-13 | ✅ |
| 0.9 | 4.40732416e-14 | ✅ |

### Scope and failure modes

- The exact oracle assumes zero trim. That is the physical solution here because both hull and compartment are symmetric about midships; it is not a general trim oracle.
- The model is free-flooding lost buoyancy with one external waterline. It does not model progressive flooding, cross-flooding, intermediate flooding stages or added weight.
- The ladder stops at 60 deg. Beyond the validated range, drainage through the damage opening can invalidate the lost-buoyancy bookkeeping.
- The wall-sided formula is invalid past atan(2T/B)=38.6598082541 deg; it is plotted only as a baseline and is not used by the PASS gate.
- No solver defect was found. The only operational friction was that the platform knowledge-base, negative-ledger and OSS-solution endpoints returned HTTP 404 during the mandated startup checks; this is recorded as ecosystem friction, not hidden.

## 6. Error judgement and reproduction

| key quantity | reference | error | <3%? | benchmark gate |
|---|---|---:|:---:|:---:|
| damaged GZ, 0–60 deg (13 points) | exact closed-form oracle | 3.26762088e-13 relative | ✅ yes | ✅ PASS |
| displaced volume at every heel | 16 m³ | ≤1e-9 relative invariant | ✅ yes | ✅ PASS |

**Explicit answer: is the key error <3%? YES.** The stricter predeclared benchmark tolerance is 1e-09.

Reproduce from the repository root:

```bash
python benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py --out runs/case_cad_damage_box_gz
python -m pytest tests/test_damage_gz.py tests/test_damage.py -q
```

Artifacts:

- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/case.json`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/spec.json`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/build_report.py`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit_independent.py`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/README.md`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit.json`
- `docs/m33313/report.md`
- `docs/m33313/damage_gz_comparison.png`
- `docs/m33313/report_receipt.json`
- `runs/case_cad_damage_box_gz/results.json`
- `runs/case_cad_damage_box_gz/result.json`
- `runs/case_cad_damage_box_gz/damage_gz_comparison.png`
- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/verdict.json`

Final verdict: **PASS**. Fail stage: `None`; failure reason: `None`.

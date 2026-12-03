# Waterplane second moments of full-breadth sine-family hulls

Use L = 10 m, B = 2 m and T = 0.8 m. At the design waterline the full breadth is w(x) = B sin(πx/L)ᵉ. For a transverse strip, integrate y² between −w/2 and +w/2 to obtain w³/12. The longitudinal second moment integrates w(x)(x − L/2)² about the centre of flotation. The two moments have units m⁴. Set e = 0 for a rectangular strip control, e = 1 and 2 for hulls with supported smooth tapers.

Writing u = x/L, direct trigonometric integration gives transverse factors 1, 4/(3π), 5/16 multiplying LB³/12. The longitudinal factors are 1/12, 1/(2π) − 4/π³ and 1/24 − 1/(4π²), multiplying BL³. Repeat at twice all three lengths. The moments grow by 16. For the two smooth hulls separately integrate the generated mesh on 21, 41 and 81 longitudinal stations with 9 vertical levels.

| e | Exact I_T | Previous I_T | Corrected I_T | Exact I_L | Previous I_L | Corrected I_L |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 6.6666667 | 0.8333333 | 6.6666667 | 166.6666667 | 333.3333333 | 166.6666667 |
| 1 | 2.8294212 | 0.4088407 | 2.8294212 | 60.2976107 | 214.5142551 | 60.2976107 |
| 2 | 2.0833333 | 0.4088407 | 2.0833333 | 32.6727415 | 214.5142551 | 32.6727415 |

The rectangular row uses the two strip routines directly. The other rows use the public hull record with equal requested fore and aft exponents. The earlier calculation used half breadth cubed in I_T, measured I_L from an end with half the breadth, and always passed the default exponent to the moment routines. On the 81-station meshes the two moments are within 0.080% of the independent trigonometric integrals in all four runs.

## Split fore and aft tapers

Set aft e = 1 and fore e = 2. The two half-waterlines give area factor 1/π + 1/4 and first-moment factor 3/16 + 3/(4π²). The flotation centre is L times their ratio, 4.63639458 m, and the exact displacement is (2/3) LBT times the area factor, 6.06197212 m³. The full surface reference recovers both. Integrating each half flank gives 21.37857444 m² wetted area and 85.51429777 m² on doubling the dimensions. The earlier area quantity scaled as volume. The split-taper comparison concerns centres, displacement and wetted area. The moment table concerns symmetric tapers.

[Corrected runs and all signed mesh errors](moments.json) · [Before correction](before.json)

```bash
PYTHONPATH=. python -m pytest -q tests/test_hydrostatics_inertia.py tests/test_hydrostatics_analytic.py tests/test_asymmetric_hull.py tests/test_stability.py tests/test_trim.py
PYTHONPATH=. python tools/verify_sine_waterplane.py --check-against docs/benchmarks/sine-waterplane/moments.json
```

To reproduce the historical table, run the same verifier against the TensorCAD sources at `d41a08fb82c8a80d78fd5cf19754eb926df9e7df`. The archived JSON contains both scales and every station count.

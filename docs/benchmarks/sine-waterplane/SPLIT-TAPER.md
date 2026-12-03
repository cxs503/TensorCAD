# Centroidal waterplane inertia for independent fore and aft tapers

The public hull reference accepts separate sine exponents forward and aft of midship. Use full breadth w = B sin(πx/L)ᵉ, with (aft, fore) equal to (1, 2) and (2, 1). Take L, B, T = 10, 2, 0.8 m and double all three dimensions for the scale test. The roll moment integrates squared transverse offsets from the longitudinal centreline. The pitch moment uses the transverse line through the centre of flotation.

Each half contributes half the symmetric form’s transverse moment and half its longitudinal moment about midship. Subtract A(x_F − L/2)² from the latter to transfer the axis to x_F. For aft 1 and fore 2, direct strip integration gives A/(LB) = 1/π + 1/4 and the first moment about the aft end divided by BL² equals 3/16 + 3/(4π²). Reversing the hull maps x_F to L − x_F. Both centroidal moments stay the same.

| Length (m) | Aft | Fore | x_F (m) | I_T (m⁴) | I_L at midship (m⁴) | I_L at x_F (m⁴) |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 1 | 2 | 4.6363946 | 2.4563773 | 46.4851761 | 44.9824636 |
| 10 | 2 | 1 | 5.3636054 | 2.4563773 | 46.4851761 | 44.9824636 |
| 20 | 1 | 2 | 9.2727892 | 39.3020364 | 743.7628178 | 719.7194179 |
| 20 | 2 | 1 | 10.7272108 | 39.3020364 | 743.7628178 | 719.7194179 |

Generate 21-, 41- and 81-station hulls with 9 vertical levels. Independently extract the actual full breadth from the waterline mesh vertices and apply two-point Gauss quadrature to each linear strip. With linear widths the moment integrands are at most cubic. All twelve mesh hydrostatic results agree with the separate strip evaluation within 1e−12 relative. On the 81-station meshes the largest relative discrepancy against the exact surface is 0.04834%. Both mirrored and scaled cases were replayed byte for byte.

[Reference values and mesh-by-mesh errors](split-moments.json) · [Symmetric controls](README.md)

```bash
PYTHONPATH=. python tools/verify_split_waterplane.py --check-against docs/benchmarks/sine-waterplane/split-moments.json
```

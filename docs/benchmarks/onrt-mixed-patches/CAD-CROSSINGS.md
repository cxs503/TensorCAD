# Exact-face station crossings versus ONRT gridded half-breadth

Use the pinned Tokyo 2015 IGES and the 8 samples/m, 0.5 × 0.125 m maximum-spacing envelope from the [bounded-sheet study](BOUNDED-SHEETS.md). On the actual uniform lattice, select the nearest longitudinal nodes to the prescribed fractions 0.125, 0.625, 0.78125, 0.8125, 0.875 and 0.9375 and heights to 0.125, 0.375, 0.625 and 0.875 of draft. The upper longitudinal quarter is deliberately oversampled. The RMS is descriptive of these 24 inputs. FreeCAD 1.0.0 / Open CASCADE 7.8.1 reads the 132 faces in millimetres; the declared units and ship scale give 0.154 ship metres per CAD millimetre and design waterline z=0.

Intersect each transverse line directly with the source faces; separately cut them with the station plane and intersect the resulting curves with the line. Sort the lateral crossings, check equal counts and compare each pair. Maximum coordinate difference was 3.509e-06 m. Both routes recover exact lateral limits on independent unit-width rectangular boxes. Compare the maximum absolute crossing coordinate against the actual production field node; a line with zero boundary crossings contributes a zero extreme. Multiple intersections can indicate separate surfaces, an inner boundary or an internal sheet. The IGES import contains no solids, so hit count alone cannot classify the intervening volume as occupied or empty.

| Station x (m) | z above nominal keel (m) | Boundary hits | Direct sample | Field half-breadth (m) | CAD extreme (m) | Difference (m) |
|---:|---:|---:|---|---:|---:|---:|
| 18.200 | 0.749 | 2 | yes | 0.98886 | 0.94083 | +0.04803 |
| 18.200 | 1.998 | 2 | yes | 1.88977 | 1.89582 | -0.00605 |
| 18.200 | 3.496 | 2 | yes | 2.54233 | 2.55728 | -0.01495 |
| 18.200 | 4.745 | 2 | yes | 2.88390 | 2.90424 | -0.02034 |
| 95.628 | 0.749 | 6 | yes | 8.53481 | 8.49702 | +0.03779 |
| 95.628 | 1.998 | 2 | yes | 8.11901 | 8.08352 | +0.03550 |
| 95.628 | 3.496 | 2 | no | 8.78824 | 8.91354 | -0.12530 |
| 95.628 | 4.745 | 2 | no | 9.14845 | 9.25162 | -0.10317 |
| 120.105 | 0.749 | 2 | yes | 0.59978 | 0.59704 | +0.00274 |
| 120.105 | 1.998 | 2 | yes | 6.04659 | 5.92960 | +0.11699 |
| 120.105 | 3.496 | 2 | no | 8.21467 | 8.21097 | +0.00370 |
| 120.105 | 4.745 | 2 | yes | 8.92340 | 8.91200 | +0.01140 |
| 125.100 | 0.749 | 2 | yes | 0.59978 | 0.59703 | +0.00275 |
| 125.100 | 1.998 | 2 | yes | 4.09716 | 1.45624 | +2.64091 |
| 125.100 | 3.496 | 2 | yes | 7.67593 | 7.71808 | -0.04216 |
| 125.100 | 4.745 | 2 | no | 8.60847 | 8.58766 | +0.02081 |
| 134.591 | 0.749 | 6 | yes | 0.38239 | 4.39972 | -4.01733 |
| 134.591 | 1.998 | 2 | yes | 0.52226 | 0.50513 | +0.01712 |
| 134.591 | 3.496 | 2 | yes | 5.80062 | 5.48986 | +0.31076 |
| 134.591 | 4.745 | 2 | yes | 7.71930 | 7.73468 | -0.01538 |
| 144.582 | 0.749 | 0 | no | 3.53386 | 0.00000 | +3.53386 |
| 144.582 | 1.998 | 0 | no | 3.83950 | 0.00000 | +3.83950 |
| 144.582 | 3.496 | 0 | no | 2.58620 | 0.00000 | +2.58620 |
| 144.582 | 4.745 | 2 | yes | 6.24774 | 5.96552 | +0.28222 |

RMS field-to-CAD extreme error is 1.54457 m. The largest absolute discrepancy is 4.01733 m at x=134.591 m and z=0.749 m. Geometric source crossings and the independent box controls accompany every score in the [raw record](cad-crossings.json). Obtain the official file from [Tokyo 2015](https://www.t2015.nmri.go.jp/onrt_gc.html). For a Debian FreeCAD installation with matching Python ABI, run:

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_cad_crossings.py /path/to/onrt.igs --check
```

# ONRT outer-envelope volume from prescribed transverse queries

Use the [32-point face-intersection benchmark](FACETED-BREADTH.md) to select the geometric query. At each (x,z) node take the extreme absolute transverse coordinate of the intersected triangles, using zero when no triangle is hit. Integrate twice the half-breadth by composite trapezoids in height and then along the ship. Keep the source waterline z=0, nominal draft 5.494 m, 0.154 ship metres per CAD millimetre and the previous longitudinal bounds. The two independent published comparisons are the NMRI mass-derived volume of 8299.5 m³ and SIMMAN series volume of 8507 m³. Their provenance and unit conversion are in the [original study](README.md).

| Requested triangle deflection (m) | Stations × heights | Outer-envelope volume (m³) | Relative to NMRI | Relative to SIMMAN |
|---:|---:|---:|---:|---:|
| 0.2 | 157 × 23 | 8784.123 | +5.839% | +3.258% |
| 0.2 | 312 × 45 | 8831.051 | +6.405% | +3.809% |
| 0.0125 | 157 × 23 | 8785.597 | +5.857% | +3.275% |
| 0.0125 | 312 × 45 | 8842.093 | +6.538% | +3.939% |

At 312 × 45 nodes the previous sampled and gap-filled field integrated to 9111.000 m³ with the same quadrature. The finest triangle result lowers that estimate by 268.908 m³. At fixed fine tessellation the denser integration grid raises the volume by 56.496 m³. The results leave both grid convergence and physical displacement open. A single extreme can span space between sheets, and the input has 132 faces and no closed solid.

Two independent runs reproduced all four rows byte for byte. Download the [Tokyo 2015 ONRT IGES](https://www.t2015.nmri.go.jp/onrt_gc.html). On the FreeCAD 1.0.0 / OCCT 7.8.1 environment used for the benchmark, run the command below to check the digest and [recorded results](faceted-volume.json).

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_faceted_volume.py /path/to/onrt.igs --check
```

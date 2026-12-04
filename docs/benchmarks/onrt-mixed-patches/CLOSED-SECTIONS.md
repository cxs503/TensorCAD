# Locally closed transverse contours on ONRT components 6 and 7

At the widest additional half-breadth in the [32-point study](COMPONENT-BREADTHS.md), select the two outboard components ranked 6 and 7 by sewn area. Cut each with a transverse plane. Require exactly one valid closed wire, construct its planar face and verify that the midpoint of the two lateral line crossings is inside. Check both crossings against direct intersections with the component. Repeat at longitudinal offsets ±0.25 m, holding the height 0.749182 m above the nominal keel. Independently check the method on a cylinder of radius 2 m at height 1 m from its axis, with exact chord 2√3 m and section area 4π m².

| Station (m) | Width inside the two contours (m) | Width between the two contours (m) |
|---:|---:|---:|
| 134.34141 | 1.217200 | 7.585713 |
| 134.59141 | 1.210267 | 7.589179 |
| 134.84141 | 1.196967 | 7.595829 |

The middle station also intersects component 5. The distance between contours 6 and 7 excludes any assertion about the occupancy of component 5. These are local sections of open source surfaces. The [archived coordinates, perimeters and areas](closed-sections.json) support reproducing the chord measurements independently of any full-ship volume estimate.

Use the [Tokyo 2015 ONRT IGES](https://www.t2015.nmri.go.jp/onrt_gc.html) and the same OCCT 7.8.1 / FreeCAD 1.0.0 runtime as the parent component study.

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_closed_sections.py /path/to/onrt.igs --check
```

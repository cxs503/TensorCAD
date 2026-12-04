# Free edges on the sewn ONRT hull surfaces

Use the Tokyo 2015 IGES with the design waterplane at z=0 and a conversion of 0.154 ship metres per FreeCAD millimetre. Apply the default FreeCAD 1.0.0 / OCCT 7.8.1 sewing operation once. Count all original faces in the resulting shells and standalone faces. Within each component obtain its topologically free edges. A standalone face is wrapped as a one-face shell. Count an entire edge as submerged only if the upper bound of its CAD bounding box is below −1 µm in ship coordinates; classify edges entirely above +1 µm separately. All other edges form a third group.

A closed 4 × 2 × 1 m box has zero free edges. Removing its upper face at z=−1 m exposes four submerged edges of known total length 12 m. Both checks pass before the ONRT measurements.

| Edge class | Free edges | Sum of edge lengths (ship m) |
|---|---:|---:|
| Entirely submerged | 3194 | 1571.136 |
| Entirely above water | 33 | 456.280 |
| Crosses or meets waterline band | 20 | 338.257 |

The 132 input faces form 15 open shells and 18 standalone faces after sewing. There are zero closed shells and zero solids. The largest component (34 faces) lies wholly above the design plane. Each of the next two components has 20 faces and 462 wholly submerged free edges totalling 565.053 m per component. Coincident or almost coincident geometry on separate components can contribute twice; these lengths measure topological free boundaries, not the width or surface area of physical openings. The [outer-envelope volume](FACETED-VOLUME.md) still requires an independent identification of the occupied intervals.

Download the [original ONRT geometry](https://www.t2015.nmri.go.jp/onrt_gc.html). The record contains the hash, kernel versions, [per-component bounds and lengths](shell-boundaries.json). Two fresh imports produced byte-identical measurements.

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_shell_boundaries.py /path/to/onrt.igs --check
```

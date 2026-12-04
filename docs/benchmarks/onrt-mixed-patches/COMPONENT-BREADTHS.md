# Which sewn components set the transverse ONRT envelope?

Use all 32 positions from the [independent face-crossing comparison](FACETED-BREADTH.md). Assign each of the 33 sewn components its descending area rank from the [free-boundary audit](SHELL-BOUNDARIES.md). Intersect each transverse line with every component whose bounding box includes the query. Compute the extreme absolute transverse coordinate for the whole set and separately for the two large partly submerged shells, ranks 2 and 3. An empty set contributes zero. The signed coordinates and component ranks are in the [numerical record](component-breadths.json).

Across all 32 points the largest difference between the complete sewn extreme and the original CAD extreme is 4.2203 µm. Four points gain more than 1 mm when including components beyond ranks 2 and 3. At each of the four points neither large shell intersects the line.

| Ship station (m) | Height above nominal keel (m) | Additional half-breadth (m) | Component ranks hit |
|---:|---:|---:|---|
| 120.105 | 0.749 | 0.597045 | 5 |
| 125.100 | 0.749 | 0.597030 | 5 |
| 134.591 | 0.749 | 4.399725 | 5, 6, 7 |
| 134.591 | 1.998 | 0.505134 | 5 |

The 24 original nodes emphasize the upper longitudinal quarter. None of the eight additional nodes gains more than 1 mm. These samples locate specific component contributions; determining occupied area between the hits still requires the topology of the wetted sections. Recompute with the [Tokyo 2015 ONRT IGES](https://www.t2015.nmri.go.jp/onrt_gc.html), FreeCAD 1.0.0 and OCCT 7.8.1.

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_component_breadths.py /path/to/onrt.igs --check
```

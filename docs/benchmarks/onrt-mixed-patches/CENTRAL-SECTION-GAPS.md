# Submerged endpoints of the central ONRT section

Use the three stations from the [closed outboard contour study](CLOSED-SECTIONS.md). Cut components 2, 3 and 5 with each station plane. These are the two largest partly submerged shells and the central component contributing crossings at the middle station. Record both endpoints of every open arc in ship metres (transverse y, vertical z, waterline z=0). For each endpoint count candidates on distinct arcs within a Euclidean distance tolerance. Require at most one candidate for every endpoint; ambiguous associations stop the audit. A two-segment control independently verifies a 0.5 mm join. The procedure counts geometric associations without modifying the IGES.

| Station x (m) | Arc pairs within 0.01 / 0.1 / 1 mm | Submerged end spacing at 1 mm (m) | Waterline end spacing (m) |
|---:|---|---:|---:|
| 134.34141 | 2 / 2 / 6 | 0.515685 | 16.553189 |
| 134.59141 | 2 / 2 / 6 | 0.494754 | 16.518222 |
| 134.84141 | 2 / 2 / 6 | 0.472276 | 16.483252 |

At each station the 1 mm association leaves four endpoints: two within 1 µm of the waterplane and two below it. The two submerged ends remain nearly half a metre apart. A waterline closure alone cannot close the measured arcs. Their spacing does not establish the shape of a missing segment and is insufficient to infer full occupied area. The record preserves the original [endpoint coordinates and pairing distances](central-section-gaps.json).

Obtain the [Tokyo 2015 ONRT source](https://www.t2015.nmri.go.jp/onrt_gc.html). Run in the FreeCAD 1.0.0 / OCCT 7.8.1 environment.

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_section_gaps.py /path/to/onrt.igs --check
```

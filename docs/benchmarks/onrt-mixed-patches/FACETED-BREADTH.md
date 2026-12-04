# Querying the ONRT triangulation at prescribed stations and heights

Use the complete Tokyo 2015 IGES, ship scale 0.154 m per CAD millimetre, nominal draft 5.494 m and source waterplane z=0. The [previous comparison](CAD-CROSSINGS.md) gives two geometric constructions of the reference at 24 lattice nodes. Add four stations at fractions 0.23, 0.46, 0.71 and 0.91 of the longitudinal range and sample each at 21% and 69% of draft. At each additional point compare direct line–face intersections with line intersections on the station cut, then take the largest absolute lateral coordinate. An empty set has zero half-breadth.

Import fresh geometry at each requested FreeCAD tessellation deflection. In ship coordinates query TensorCAD's triangle envelope at the exact station and height. The query locates triangles in longitudinal slabs, interpolates the transverse coordinate within each projected triangle and returns its maximum absolute value. All dimensions in the table are ship metres.

| Requested deflection | Triangles | RMS, original 24 | Peak, original 24 | RMS, additional 8 | Peak, additional 8 |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 86,221 | 0.014014 | 0.057182 | 0.008022 | 0.016818 |
| 0.05 | 109,181 | 0.013196 | 0.057182 | 0.007801 | 0.016818 |
| 0.0125 | 116,886 | 0.012793 | 0.057182 | 0.007776 | 0.016818 |

The sampled and gap-filled field had 1.544567 m RMS on the original 24 nodes. The triangle envelope reduces that error to 0.012793 m at the finest setting. The peak remains 0.057182 m across the three settings. The additional stations measure generalization at eight prescribed points. Both geometric constructions use OCCT. Inferring occupied intervals and displacement from this collection of open faces requires additional information on their connectivity.

Get the [Tokyo 2015 source geometry](https://www.t2015.nmri.go.jp/onrt_gc.html). Use FreeCAD 1.0.0 with OCCT 7.8.1. The regression checks the input digest, per-node values, mesh counts and summaries against the [archived results](faceted-breadth.json).

```sh
export QT_QPA_PLATFORM=offscreen PYTHONPATH=.:/usr/lib/freecad-python3/lib
/usr/bin/python3 tools/baseline_fleet/verify_onrt_faceted_breadth.py /path/to/onrt.igs --check
```

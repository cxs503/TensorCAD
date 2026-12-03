# Declaring symmetry for hydrostatics on the open KCS patch sheet

The frozen IGES file carries 55 untrimmed patches of one side of the hull. The centreplane is y = 0, the design draft is 10.8 m, and the archived NMRI comparison values are 52,030 m³ displacement and 32.2 m beam. Triangulate each patch on uniform 17 × 17 and 33 × 33 parameter grids. Use the original sheets directly with 19 longitudinal stations and 12 vertical integration intervals. Pass the same vertices and faces to both measurements on each grid.

| Samples per patch axis | Symmetry | Minimum y (mm) | Full displacement (m³) | Error | Full beam (m) |
|---:|---|---:|---:|---:|---:|
| 17 | inferred / declared half | 0 | 51,892.562 | −0.26415% | 32.20543 |
| 33 | inferred | −0.09317 | 0.139 | −99.99973% | 0 |
| 33 | declared half | −0.09317 | 51,896.979 | −0.25566% | 32.20734 |

With 33 points per parameter axis the curved surface extends a fraction of a millimetre across the centreplane. Automatic bounding-box classification then selects a full hull. On a one-sided sheet many section rays have a single intersection, giving a zero two-sided span. Pass the documented model symmetry as `half_model=True` to measure half-breadth and double the section integral, beam and plating area consistently. Use `half_model=False` for a known full hull, including one translated away from the origin. The option requires a known frame and model convention. The recorded raw plating sum includes overlapping source patches and is unsuitable for accepting wetted area.

```bash
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_model_symmetry.py --check-against docs/benchmarks/kcs-displacement/model-symmetry.json
```

[All four observations](model-symmetry.json) · [Input, draft and archived references](README.md)

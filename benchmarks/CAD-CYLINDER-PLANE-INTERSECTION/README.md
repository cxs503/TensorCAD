# CAD-CYLINDER-PLANE-INTERSECTION

**PASS** — oblique NURBS cylinder-plane intersection, seam closure, Newell area, and chord convergence.

## Reproduce

```bash
python benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/run.py --out runs/CAD-CYLINDER-PLANE-INTERSECTION
```

The runner reads `case.json`, executes all four predeclared grids with `refine_levels=0`, writes `results.json` and `verdict.json`, and emits two figures. It exits non-zero on FAIL.

## Predeclared gate

- one closed branch at the finest grid;
- closure defect <= 1e-09 m;
- max cylinder/plane residual <= 1e-09 m;
- finest perimeter and area relative errors <= 0.0001;
- minimum consecutive order >= 1.8 with monotonic error decrease.

## Result

Finest perimeter error = 6.268e-06; area error = 2.502e-05; minimum observed order = 1.948080.

## Scope limitation

The case intentionally uses `refine_levels=0`. The known `refine_levels>=1` oblique-seam `NURBSError` is not certified by this PASS. No OCCT parity is claimed.

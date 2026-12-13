# CAD-GAUSS-BONNET-MULTI-TOPO

## Problem

Verify the **polyhedral (discrete) Gauss-Bonnet theorem** on three different closed
triangulated surfaces with the TensorCAD library capability `TriMesh.gauss_bonnet`:

```
sum_v ( 2*pi - sum of the face angles incident to v )  ==  2*pi * chi ,   chi = V - E + F
```

The theorem is **orientability-free**, so the case covers a genus-0 sphere (chi = 2),
a genus-1 torus (chi = 0) and the **non-orientable Klein bottle** (chi = 0).  The torus
and the Klein bottle share chi = 0, so the angle-defect sum alone cannot separate them:
the Klein bottle is identified by an independent orientability test.

## Parameters (from `case.json`)

| body | generator | geometry | chi |
|---|---|---|---|
| sphere | `mesh_formats.icosphere` | R = 1.0 m, subdivisions = 4 | 2 |
| torus | `mesh_formats.torus` | R = 2.0 m, r = 1.0 m, nu = nv = 96 | 0 |
| Klein bottle | `mesh_formats.klein_bottle` | R = 3.0 m, nu = nv = 64 | 0 |

## Reference vs got (numbers read from `multi_topology_validation.json`)

| body | reference 2*pi*chi | got sum_defect | abs error | rel error | gate |
|---|---|---|---|---|---|
| sphere | 12.566370614359172 | 12.56637061435859 | 5.826e-13 | 4.637e-14 | PASS |
| torus | 0.0 | -2.2302160118670145e-12 | 2.230e-12 | n/a (ref = 0) | PASS |
| klein_bottle | 0.0 | -9.334755191048316e-13 | 9.335e-13 | n/a (ref = 0) | PASS |

Reference source: Borovik & Bolsinov, 'A Euclidean, combinatorial, and polyhedral Gauss-Bonnet theorem', Selecta Math. (N.S.) 19 (2013) 31-73 (polyhedral Gauss-Bonnet: sum_v (2*pi - sum of incident face angles) = 2*pi*chi for any closed polyhedral surface)

## Judging criteria (predeclared in `case.json`)

* **C1** `|sum_defect - 2*pi*chi| < 1e-06` for every topology -> **PASS**
* **C2** `V - E + F` recomputed independently from mesh connectivity equals chi -> **PASS**
* **C3** the reference `2*pi*chi` recomputed by four independent pi routes
  (CPython `math.pi`, NumPy `np.pi`, mpmath at 60 dps, and the Machin arctan series
  computed from scratch in 60-digit `Decimal`), agreeing to <= 1 ulp -> **PASS**

## Reproduction

```bash
python benchmarks/cad-gauss-bonnet/run_multi_topology.py     # writes the deliverable + verdict.json
python benchmarks/cad-gauss-bonnet/make_figure.py             # figure from the frozen deliverable
python benchmarks/cad-gauss-bonnet/gen_report.py              # paper-level report (docs/m31854/)
```

## Limitations

* The discrete Gauss-Bonnet residual is **round-off only** -- it is a topological
  identity, not an approximation error, so it must NOT be judged by "does it converge".
* The Klein bottle is realised as the classical **figure-8 immersion**, which is
  self-intersecting (no embedding of the Klein bottle in R^3 exists).  The angle-defect
  sum is a combinatorial invariant of the closed triangulation
  (`sum = 2*pi*V - pi*F = 2*pi*(V - E + F)`), so the self-intersection does not affect
  it; the **signed volume of the Klein bottle is meaningless** and is not used as an
  oracle.
* The van Oosterom & Strackee signed-solid-angle anchor (4*pi) applies only to closed
  **orientable** surfaces enclosing the observation point (sphere centre / torus tube
  centre) -- it is reported as *not applicable* for the Klein bottle, which is
  expected rather than a failure.
* The case requires closed manifolds: a mesh with boundary edges or non-manifold edges
  fails C2 outright instead of producing a wrong number.

"""Geometry-only sensitivity sweep; retain every failure."""
import json
from .suboff_shape_optimization import run


def main():
    records = []
    for modes in (8,16,32):
        for factor in (None,1.,1.1,1.2):
            try:
                record = run(modes, coefficient_bound=1., curvature_factor=factor)
            except Exception as exc:
                record = dict(modes=modes, curvature_factor=factor,
                              dense_pass=False, error=str(exc))
            records.append(record)
    with open("curvature-sweep.json","w") as f:
        json.dump(records,f,indent=2,allow_nan=False)
    print(json.dumps(records,indent=2,allow_nan=False))
    return 0 if all(r["dense_pass"] for r in records) else 1


if __name__ == "__main__":
    raise SystemExit(main())

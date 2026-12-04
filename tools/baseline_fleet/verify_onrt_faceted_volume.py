"""Integrate the ONRT outer triangle envelope at two spatial resolutions."""
import argparse
import hashlib
import json
from pathlib import Path

from tensorcad.fleet_baseline import HalfBreadthField, field_integrals
from tensorcad.geomquality.hull_surface import envelope_breadth
from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify
from tools.baseline_fleet.verify_onrt_faceted_breadth import hull_slabs


def measure(path):
    baseline = json.loads(RECORD.with_name("bounded-sheets.json").read_bytes())
    geometry = json.loads(RECORD.with_name("faceted-breadth.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest() != geometry["iges_sha256"]:
        raise ValueError("unexpected ONRT geometry")
    fine = baseline["runs"][-1]
    lo, hi = fine["x_bounds_m"]
    draft = geometry["draft_m"]
    refs = baseline["reference_volumes_m3"]
    runs = []
    for tolerance in (.2, .0125):
        slabs, count = hull_slabs(path, tolerance, geometry["ship_m_per_cad_mm"], draft)
        for nx, nz in ((157, 23), (fine["nx"], fine["nz"])):
            dx, dz = (hi-lo)/(nx-1), draft/(nz-1)
            half = [[envelope_breadth(slabs, lo+i*dx, k*dz) for k in range(nz)] for i in range(nx)]
            hydro = field_integrals(HalfBreadthField(lo, dx, dz, half))
            errors = {name: 100*(hydro["volume_m3"]/ref-1) for name, ref in refs.items()}
            runs.append(dict(deflection_m=tolerance, triangles=count, nx=nx, nz=nz, dx_m=dx,
                             dz_m=dz, hydrostatics=hydro, error_percent=errors))
    return dict(iges_sha256=geometry["iges_sha256"], x_bounds_m=[lo, hi], draft_m=draft,
                reference_volumes_m3=refs, original_sampled_field_m3=fine["complete"]["field_volume_m3"],
                runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = measure(args.iges)
    if args.check:
        verify(result, json.loads(RECORD.with_name("faceted-volume.json").read_bytes()))
    print(json.dumps(result, indent=2, allow_nan=False))

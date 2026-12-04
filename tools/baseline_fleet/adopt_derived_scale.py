#!/usr/bin/env python3
"""Synchronize the JBC scale using the published reference.

The default command and --check use the archived publication. An explicit historical
--record can still be replayed on a legacy manifest without a published basis.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

DEFAULT_SPECS = REPO / "benchmarks" / "verified" / "baseline_fleet" / "fleet_specs.json"
DEFAULT_RECORD = REPO / "artifacts" / "baseline_fleet" / "jbc_model_scale.json"
HULL = "JBC"


def derived_scale(record_path: Path) -> tuple[float, str]:
    """Return ``(scale, basis)`` from the record, refusing anything unrecognised."""
    record = json.loads(record_path.read_text())
    if record.get("schema") != "tensorcad.fleet.model_scale.v1":
        raise SystemExit(f"{record_path}: unexpected schema {record.get('schema')!r}")
    scale = float(record["scale_derived"]["value"])
    spread = record["scale_derived"].get("relative_half_spread")
    published = record.get("published_full_scale", {})
    page = record["sources"]["particulars_page"]["sha256"][:16]
    archive = record["sources"]["iges_archive"]["sha256"][:16]
    basis = (
        "model scale derived from the publisher CAD (no scale row is published):"
        f" B={published['beam_m']['value']:g} m / D={published['depth_m']['value']:g} m"
        f" over the measured model spans, half-spread {spread:.2%};"
        f" record {record_path.name if not record_path.is_relative_to(REPO) else record_path.relative_to(REPO)}"
        f" (page sha256 {page}…, archive sha256 {archive}…)"
    )
    return scale, basis


def sync(specs_path: Path, record_path: Path, *, write: bool) -> int:
    document = json.loads(specs_path.read_text())
    hits = [ship for ship in document.get("ships", []) if ship.get("name") == HULL]
    if len(hits) != 1:
        print(f"FAIL {specs_path}: expected exactly one {HULL} entry, found {len(hits)}")
        return 1
    ship = hits[0]
    current = ship.get("geometry_scale")
    references = ship.get("published_references", {}).get("displacement_volume", {})
    if (record_path.resolve() == DEFAULT_RECORD.resolve()
            or ship.get("scale_basis", "").startswith("published model scale ratio of ")
            or any(entry.get("source") == "jbc_cfdletters" for entry in references.get("entries", []))):
        from tools.baseline_fleet.build_fleet import published_jbc_scale

        scale, basis = published_jbc_scale()
    else:
        scale, basis = derived_scale(record_path)
    in_sync = current is not None and abs(float(current) - scale) <= 1e-9
    if in_sync:
        print(f"OK {HULL} geometry_scale {scale:.5f} matches the record")
        return 0
    if not write:
        print(
            f"FAIL {HULL} geometry_scale is {current!r}, record says {scale:.5f}:"
            f" the manifest does not use the reference scale"
        )
        return 1
    ship["geometry_scale"] = scale
    ship["scale_basis"] = basis
    specs_path.write_text(json.dumps(document, indent=2) + "\n")
    print(f"wrote {specs_path}: {HULL} geometry_scale {scale:.5f}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--specs", default=str(DEFAULT_SPECS))
    parser.add_argument("--record", default=str(DEFAULT_RECORD))
    parser.add_argument("--check", action="store_true",
                        help="verify the manifest already carries the reference scale")
    args = parser.parse_args(argv)
    return sync(Path(args.specs), Path(args.record), write=not args.check)


if __name__ == "__main__":
    raise SystemExit(main())
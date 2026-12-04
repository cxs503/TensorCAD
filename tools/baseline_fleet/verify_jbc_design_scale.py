"""Reconcile JBC model and full-scale particulars from the archived source excerpts."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
FLEET = ROOT / 'benchmarks/verified/baseline_fleet'


def model_pair(text, label, next_label):
    part = text.split(label,1)[1].split(next_label,1)[0]
    numbers = re.findall(r'(?<!\d)\d+(?:\.\d+)?', part.split('[',1)[0])
    if len(numbers) != 2:
        raise ValueError(f'expected full and model values for {label}')
    return tuple(map(float,numbers))


def measure():
    spec_path = FLEET / 'fleet_specs.json'
    baseline_path = FLEET / 'result.json'
    spec = next(s for s in json.loads(spec_path.read_bytes())['ships'] if s['name']=='JBC')
    baseline = json.loads(baseline_path.read_bytes())['hulls']['JBC']
    entries = {r['source']:r for r in spec['published_references']['displacement_volume']['entries']}
    paper = entries['jbc_scse']['label']
    declared = float(re.search(r'Scale\s+λ\s+([\d.]+)',entries['jbc_cfdletters']['label'])[1])
    if spec['geometry_scale'] != declared or declared <= 0:
        raise ValueError('fleet scale and cited table differ')
    rows = []
    for name, unit, power, (full, reported), places in (
        ('beam','m',1,model_pair(paper,'Beam','Depth'),3),
        ('draft','m',1,model_pair(paper,'Draft','Displacement'),4),
        ('displacement','m³',3,model_pair(paper,'Displacement volume','Wetted surface'),4),
    ):
        expected = full / declared**power
        field = {'beam':'beam','draft':'draft','displacement':'published_volume_m3'}[name]
        if full != spec[field] or abs(expected-reported) > .5*10**(-places) + 1.e-12:
            raise ArithmeticError(f'{name}: model value differs beyond reported precision')
        rows.append(dict(quantity=name, unit=unit, scale_exponent=power, full=full,
                         reported_model=reported, calculated_model=expected,
                         model_difference=expected-reported, model_decimals=places))
    ref = float(entries['t2015_jbc']['raw'])
    capacity = spec['length_pp'] * spec['beam'] * spec['draft']
    cb = ref / capacity
    error = 100*(baseline['got_volume_m3']/ref-1.)
    if (ref != spec['published_volume_m3'] or baseline['ref_volume_m3'] != ref
            or round(cb,3) != spec['published_cb']
            or not math.isclose(error,baseline['rel_error_percent'],abs_tol=1.e-10)):
        raise ArithmeticError('archive baseline or dimensionless coefficient differs')
    return dict(scale=declared, quantities=rows, implied_block_coefficient=cb,
                published_block_coefficient=spec['published_cb'],
                historical_reconstruction_m3=baseline['got_volume_m3'],
                historical_volume_error_percent=error, iges_sha256=spec['iges_sha256'],
                source_entries=[entries[k] for k in ('t2015_jbc','jbc_cfdletters','jbc_scse')],
                input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (spec_path,baseline_path)})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check-against',type=Path)
    args=p.parse_args()
    result=measure()
    if args.check_against and json.loads(args.check_against.read_bytes())!=result:
        raise ValueError('archived JBC reference audit differs')
    print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))

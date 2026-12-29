"""Puts the saved blinded results into demo.in. Writes demo/index.html."""
import csv
import json
from pathlib import Path
import alias as a

HERE = Path(__file__).resolve().parent
NAMES = {'as set': 'As the condition set them', 'plus half pitch': 'Plus a scan at half the pitch',
         'plus shifted': 'Plus a scan shifted a quarter pitch', 'plus quarter pitch': 'Plus a scan at a quarter of the pitch'}


def data():
    result = json.loads((HERE/'blind'/'results.json').read_text())
    with (HERE/'blind'/'rows.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    conditions = []
    for c in result['conditions']:
        rungs = {}
        for name, r in c['rungs'].items():
            mine = [q for q in rows if q['condition'] == c['id'] and q['rung'] == name]
            rungs[name] = dict(hidden=r['hidden'], reason=', '.join(sorted({q['reason'] for q in mine if q['reason']})),
                               rows=[[int(q['seed']), float(q['rel_error']), int(q['status'] == 'resolved')]
                                     for q in mine])
        conditions.append(dict({k: c[k] for k in ('id', 'role', 'surface_modes', 'assumed_modes', 'acquisition',
                                                  'noise_sd_nm', 'added_component')}, rungs=rungs))
    return dict(source='simulated', rms_um=a.RMS, slow=a.PAIR[0], fast=a.PAIR[1], phase=a.PHASE, rung_names=NAMES,
                start=next(i for i, c in enumerate(conditions) if c['id'] == 'C7'), conditions=conditions)


def build():
    page = (HERE/'demo.in').read_text()
    assert page.count('/*DATA*/null') == 1
    (HERE/'demo').mkdir(exist_ok=True)
    (HERE/'demo'/'index.html').write_text(page.replace('/*DATA*/null', json.dumps(data(), separators=(',', ':'))))


if __name__ == '__main__':
    build()

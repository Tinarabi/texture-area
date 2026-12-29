"""Exploratory, written after the blinded results: C5 and C7 with a limit that covers their waves.

The new limit is chosen with knowledge of the surfaces, so this shows what the scans could carry,
not what the test would have done. Same surfaces, noise draws and decision rule. Writes blind/followup.json.
"""
import json
import math
from pathlib import Path
import numpy as np
import alias as a
import blind
import construct

HERE = Path(__file__).resolve().parent


def run(settings, c):
    a.SIDE = float(settings['footprint_um'])
    waves = construct.terms(settings, c, settings['seeds'][0])[0]
    limit = math.ceil(np.hypot(*waves.T).max()-1e-9)
    out = []
    for name, scan in blind.ladder(blind.scan_tuple(c, a.SIDE)).items():
        errors, reasons = [], {}
        every = []
        for rung in blind.ladder(blind.scan_tuple(c, a.SIDE)).values():
            every += [s for s in rung if s not in every]
        for seed in settings['seeds']:
            waves, cos, sin = construct.terms(settings, c, seed)
            z = [blind.sample(waves, cos, sin, c['acquisition'], *s)
                 + construct.noise(settings, c, seed, every.index(s), len(a.nodes(*s)))/1000 for s in scan]
            d = a.recover(np.concatenate(z), c['noise_sd_nm'], limit, c['acquisition'], scan)
            if d['status'] == 'resolved':
                errors.append(d['ratio']/blind.reference(waves, cos, sin)['true_ratio']-1)
            else:
                reasons[d['reason']] = reasons.get(d['reason'], 0)+1
        out.append(dict(condition=c['id'], rung=name, assumed_modes=limit, simulations=len(settings['seeds']),
                        resolved=len(errors), within_budget=sum(abs(e) <= a.BUDGET for e in errors),
                        worst_error=max(map(abs, errors)) if errors else None, refused=reasons))
    return out


if __name__ == '__main__':
    settings = json.loads((HERE/'blind-settings.json').read_text())
    rows = [r for c in settings['conditions'] if not blind.inside(c) for r in run(settings, c)]
    a.write(HERE/'blind'/'followup.json', json.dumps(dict(source='simulated', status='exploratory', rows=rows), indent=1)+'\n')
    for r in rows:
        print(r)

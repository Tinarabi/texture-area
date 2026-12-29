"""Offline page and still figure for the pair of surfaces that leave identical samples."""
import json
import math
from pathlib import Path
import numpy as np
import alias as a

TEAL, RUST, INK, SOFT = '#08686c', '#a23d15', '#142f37', '#52666a'
ASSUMED = (None, 4, 14)


def state(scan_name, how):
    """What one choice of scan and acquisition leaves of the pair. No noise."""
    scan = a.SCANS[scan_name]
    base, other = (a.PAIR[0], a.PHASE), (a.PAIR[1], a.PHASE)
    out = dict(scan=scan_name, acquisition=how, max_difference_um=a.difference(base, other, scan, how), samples=[])
    for f in a.PAIR:
        out['samples'].append([[[round(float(x), 2), round(float(z), 6)] for x, z in
                                zip(xs, a.gain(f, how, p)*a.height(xs, f))]
                               for (p, _), xs in zip(scan, a.positions(scan))])
    out['surfaces'] = []
    for f in a.PAIR:
        row = []
        for k in ASSUMED:
            x = [a.nodes(p, o)[:, 0] for p, o in scan]
            z = np.concatenate([a.gain(f, how, p)*a.height(v, f) for (p, _), v in zip(scan, x)])
            d = a.recover(z, 0., k, how, scan)
            row.append(dict(status=d['status'], reason=d['reason'],
                            ratio=None if d['status'] != 'resolved' else d['ratio']))
        out['surfaces'].append(row)
    return out


def page_data(result):
    pair = result['pair']
    scans = {s['scan']: s for s in pair['scans']}
    states = [state(s, h) for s in a.SCANS for h in a.ACQUISITIONS]
    for q in states:
        if q['acquisition'] == 'point':
            v = scans[q['scan']]
            q['partner'] = dict(frequency=v['surviving_frequency'], ratio=v['surviving_ratio'])
        else:
            c = next(c for c in pair['acquisition'] if c['acquisition'] == q['acquisition'])
            q['copy'] = dict(rms_nm=c['rms_needed_to_copy_um']*1000, ratio=c['ratio_of_copy'])
    return dict(frequencies=list(a.PAIR), phase_rad=a.PHASE, rms_nm=a.RMS*1000, true=pair['ratio_elliptic'],
                assumed_cycles_per_um=[None if k is None else k/a.SIDE for k in ASSUMED], states=states)


def figure(data):
    q = data['states'][0]
    s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 740" font-family="sans-serif">'
         '<rect width="960" height="740" fill="#faf9f3"/>']

    def text(x, y, t, size=16, fill=INK, extra=''):
        s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" {extra}>{t}</text>')

    def X(x):
        return 80+x*53

    text(30, 34, 'The same 17 samples, two different surfaces', 22)
    text(30, 62, f'Area / footprint: ambiguous, {data["true"][0]:.3f} or {data["true"][1]:.3f}', 22, RUST,
         'font-weight="bold"')
    text(30, 86, 'Simulated waves, 250 nm RMS each, sampled every 1 μm. Largest sample difference below 0.000000000001 μm.', 15, SOFT)
    for row, (title, waves) in enumerate((('Both sets of samples, one on the other', (0, 1)),
                                          ('0.125 cycles per μm', (0,)), ('1.125 cycles per μm', (1,)))):
        mid = 196+200*row

        def Y(z):
            return mid-z*150
        text(30, mid-84, title, 17, INK if row == 0 else (TEAL, RUST)[row-1])
        for v in (-.4, 0, .4):
            s.append(f'<path d="M80 {Y(v):.1f}H928" stroke="#d3dbd8"/>')
            text(70, Y(v)+5, f'{v*1000:.0f}', 13, SOFT, 'text-anchor="end"')
        for w in waves:
            color = (TEAL, RUST)[w]
            if row:
                x = np.linspace(0, 16, 1600)
                s.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.8" points="'
                         + ' '.join(f'{X(u):.1f},{Y(v):.1f}' for u, v in zip(x, a.height(x, a.PAIR[w]))) + '"/>')
            for u, v in q['samples'][w][0]:
                s.append(f'<circle cx="{X(u):.1f}" cy="{Y(v):.1f}" '
                         + (f'r="7" fill="none" stroke="{color}" stroke-width="2.5"/>' if w == 0 else
                            f'r="3.5" fill="{color}"/>'))
        for u in range(0, 17, 4):
            text(X(u), mid+80, u, 13, SOFT, 'text-anchor="middle"')
        text(30, mid-68, 'height (nm)', 12, SOFT)
    text(928, 703, 'position on the surface (μm)', 15, SOFT, 'text-anchor="end"')
    text(30, 728, 'Rings: samples of the slow wave. Dots: samples of the fast wave.', 15, SOFT)
    return '\n'.join(s)+'\n</svg>\n'


def build(result):
    data = page_data(result)
    page = (Path(__file__).resolve().parent/'alias.in').read_text()
    assert page.count('/*DATA*/null') == 1
    a.OUT.mkdir(exist_ok=True)
    (a.OUT/'index.html').write_text(page.replace('/*DATA*/null', json.dumps(data, separators=(',', ':'))))
    (a.OUT/'pair.svg').write_text(figure(data))


if __name__ == '__main__':
    build(json.loads((a.OUT/'results.json').read_text()))

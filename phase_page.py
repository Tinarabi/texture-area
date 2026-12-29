"""Offline page and still figure from the arrays of phase.py."""
import json
import math
from pathlib import Path
import numpy as np
import phase as p

TEAL, RUST, INK, SOFT = '#08686c', '#a23d15', '#142f37', '#5a6d70'


def text(x, y, t, size=15, fill=INK, extra=''):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" {extra}>{t}</text>'


def line(xy, color, width=2, extra=''):
    return '<polyline fill="none" stroke="%s" stroke-width="%s" %s points="%s"/>' % (
        color, width, extra, ' '.join(f'{x:.2f},{y:.2f}' for x, y in xy))


def figure(rows, result):
    """Three scans of one surface above, the range over all starting points below."""
    s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 700" font-family="sans-serif">'
         '<rect width="960" height="700" fill="#faf9f3"/>',
         text(30, 36, 'One surface, one pitch of 1 μm, three starting points', 22),
         text(30, 60, f'Simulated 2 μm wave, 250 nm RMS. True area {result["true_ratio"]["2 um"]:.3f} × footprint. First 6 of 16 μm shown, height drawn 1.5 times too large.', 15, SOFT)]
    scale = 40
    for i, (deg, ratio) in enumerate(result['ratio_at_1000_nm_by_phase_degrees'].items()):
        x0, y0 = 40+i*310, 170
        phi = math.radians(int(deg))
        x = np.linspace(0, 6, 400)
        s.append(line(zip(x0+x*scale, y0-60*p.A*1e6*np.sin(np.pi*x+phi)), '#9db2b0', 7))
        n = np.arange(7)
        z = p.A*1e6*np.sin(np.pi*n+phi)
        s.append(line(zip(x0+n*scale, y0-60*z), RUST, 2.5))
        s += [f'<circle cx="{x0+a*scale:.1f}" cy="{y0-60*b:.2f}" r="5.5" fill="{RUST}"/>' for a, b in zip(n, z)]
        s.append(text(x0, 112, f'Start at {int(int(deg)/360*2000)} nm', 17))
        s.append(text(x0, 240, f'{ratio:.3f} × footprint', 21, RUST))
        s.append(text(x0, 262, f'misses {256*(result["true_ratio"]["2 um"]-ratio):.1f} μm²', 15, SOFT))
    X = lambda pitch: 70+(math.log(pitch/31.25)/math.log(64))*840
    Y = lambda r: 630-(r-1)/.3*270
    s.append(text(30, 318, 'All starting points. Bars run from the least to the greatest area, dots are means.', 18))
    for r in (1, 1.1, 1.2, 1.3):
        s += [line([(70, Y(r)), (930, Y(r))], '#d3dbd8', 1), text(60, Y(r)+5, f'{r:.1f}', 15, SOFT, 'text-anchor="end"')]
    for pitch in (31.25, 62.5, 125, 250, 500, 1000, 2000):
        s.append(text(X(pitch), 652, f'{pitch:g}', 15, SOFT, 'text-anchor="middle"'))
    s.append(text(930, 680, 'Pitch (nm)', 15, SOFT, 'text-anchor="end"'))
    s.append(text(30, 344, 'Area / footprint', 15, SOFT))
    for w, col, dx in ((8., TEAL, -4), (2., RUST, 4)):
        q = [r for r in rows if r['wavelength_um'] == w and r['treatment'] == 'point samples']
        s.append(line([(70, Y(q[0]['true'])), (930, Y(q[0]['true']))], col, 1.5, 'stroke-dasharray="6 5"'))
        for r in q:
            x = X(r['pitch_nm'])+dx
            s.append(line([(x, Y(r['least'])), (x, Y(r['most']))], col, 6, 'stroke-linecap="round" opacity=".55"'))
            s.append(f'<circle cx="{x:.1f}" cy="{Y(r["mean"]):.2f}" r="4" fill="{col}"/>')
        s.append(text(76, Y(q[0]['true'])-9, f'{w:g} μm wave, dashed line true', 16, col))
    (p.OUT/'starts.svg').write_text('\n'.join(s)+'\n</svg>\n')


def build(rows, result):
    figure(rows, result)
    data = dict(cells=p.CELLS, treatments=p.TREATMENTS, true=[p.continuum(c) for c in p.WAVES],
                rows=[[[[r[k] for k in ('least', 'mean', 'most')] for r in rows
                        if r['wavelength_um'] == 16/c and r['treatment'] == t] for t in p.TREATMENTS] for c in p.WAVES])
    page = (Path(__file__).resolve().parent/'phase.in').read_text()
    assert page.count('/*DATA*/null') == 1
    (p.OUT/'index.html').write_text(page.replace('/*DATA*/null', json.dumps(data, separators=(',', ':'))))

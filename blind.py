"""Blinded synthetic textures through the unchanged recoverability test. Writes blind/.

    python blind.py                      all conditions of blind-settings.json
    python blind.py --settings FILE --construct FILE.py --out DIR     a pilot

Lengths in micrometres, noise and RMS in nanometres, wave vectors in cycles per footprint.
construct.py turns the settings' text into surfaces and noise. It holds no decision rule:
    terms(settings, condition, seed)                    -> waves (n, 2), cosine and sine amplitudes in um
    noise(settings, condition, seed, scan_index, size)  -> heights to add, in nm
The test itself is alias.recover. Areas are geometric area over footprint.
"""
import argparse
import csv
import importlib.util
import json
import math
from pathlib import Path
import numpy as np
import alias as a
from texture import area

HERE = Path(__file__).resolve().parent
GRID = 512                  # reference quadrature, nodes per side
QMAX = 40                   # hidden-wave search, cycles per footprint
HIDDEN = 1e-6               # unexplained share of a wave's samples that counts as none
SHARE = .95                 # of resolved values within a.BUDGET, a count rule per condition
RUNGS = ('as set', 'plus half pitch', 'plus shifted', 'plus quarter pitch')


def scan_tuple(condition, side):
    out = []
    for s in condition['scans']:
        if round(side/s['pitch_um']) != s['samples_per_side'] or abs(s['samples_per_side']*s['pitch_um']-side) > 1e-9:
            raise ValueError(f"scan does not cover the footprint: {s}")
        out.append((float(s['pitch_um']), float(s['origin_um'])))
    return tuple(out)


def ladder(scan):
    """The condition's scans, then the same with one more scan. Fixed before the settings were read."""
    p = scan[0][0]
    out = {RUNGS[0]: scan}
    for name, extra in zip(RUNGS[1:], ((p/2, 0.), (p, p/4), (p/4, 0.))):
        if extra not in scan:
            out[name] = scan+(extra,)
    return out


def sample(waves, cos, sin, how, pitch, origin):
    """Samples of a sum of plane waves, in the order of alias.design."""
    angle = 2*np.pi/a.SIDE*a.nodes(pitch, origin) @ waves.T
    if how == 'pixel':
        h = np.sinc(waves[:, 0]*pitch/a.SIDE)*np.sinc(waves[:, 1]*pitch/a.SIDE)
    else:
        h = a.gain(np.hypot(*waves.T)/a.SIDE, how)
    return np.cos(angle) @ (h*cos)+np.sin(angle) @ (h*sin)


def reference(waves, cos, sin, n=GRID):
    """Area, RMS height and RMS slope of the continuous surface by uniform quadrature, gradient from the waves."""
    t = (np.arange(n)+.5)*a.SIDE/n
    ex = np.exp(2j*np.pi/a.SIDE*np.outer(t, waves[:, 0]))
    ey = np.exp(2j*np.pi/a.SIDE*np.outer(t, waves[:, 1]))
    c = cos-1j*sin

    def field(weight):
        return ((ey*(c*weight)) @ ex.T).real
    z = field(1)
    gx, gy = (field(2j*np.pi/a.SIDE*waves[:, i]) for i in (0, 1))
    return dict(true_ratio=float(np.sqrt(1+gx**2+gy**2).mean()), rms_nm=float(z.std()*1000),
                slope_rms=float(np.sqrt((gx**2+gy**2).mean())))


def mesh_reference(waves, cos, sin, n=GRID):
    """The same area from triangles on the closed footprint, both diagonals."""
    t = np.arange(n+1)*a.SIDE/n
    ex = np.exp(2j*np.pi/a.SIDE*np.outer(t, waves[:, 0]))
    ey = np.exp(2j*np.pi/a.SIDE*np.outer(t, waves[:, 1]))
    z = ((ey*(cos-1j*sin)) @ ex.T).real
    return [float(area(z, a.SIDE/n, reverse)/a.SIDE**2) for reverse in (False, True)]


def hidden_waves(k, how, scan, qmax=QMAX):
    """Waves above the assumed limit that some phase and amplitude reproduce in the fitted band exactly.

    Returns None when the scans cannot even separate the waves inside the limit.
    """
    m = a.model(k, how, scan)
    if not m.full:
        return None
    u = np.linalg.qr(m.phi)[0]
    q = np.array([(x, y) for y in range(qmax+1) for x in range(-qmax, qmax+1)
                  if (y > 0 or x > 0) and k*k < x*x+y*y <= qmax*qmax], float)
    cos, sin = [], []
    for pitch, origin in scan:
        angle = 2*np.pi/a.SIDE*a.nodes(pitch, origin) @ q.T
        h = (np.sinc(q[:, 0]*pitch/a.SIDE)*np.sinc(q[:, 1]*pitch/a.SIDE) if how == 'pixel'
             else a.gain(np.hypot(*q.T)/a.SIDE, how))
        cos.append(np.cos(angle)*h)
        sin.append(np.sin(angle)*h)
    cos, sin = np.vstack(cos), np.vstack(sin)
    cos -= u @ (u.T @ cos)
    sin -= u @ (u.T @ sin)
    cc, ss, cs = (cos*cos).sum(0), (sin*sin).sum(0), (cos*sin).sum(0)
    least = (cc+ss)/2-np.sqrt(((cc-ss)/2)**2+cs**2)     # smallest eigenvalue over all phases
    share = np.sqrt(np.maximum(least, 0)/(len(cos)/2))
    return q[share < HIDDEN].astype(int)


def describe_hidden(k, how, scan, rms_nm):
    q = hidden_waves(k, how, scan)
    if q is None:
        return dict(separable=False, count=None, lowest_cycles_per_um=None, lowest_wave=None, sine_area_ratio=None)
    if not len(q):
        return dict(separable=True, count=0, lowest_cycles_per_um=None, lowest_wave=None, sine_area_ratio=None)
    r = np.hypot(*q.T)
    i = int(np.argmin(r))
    f = float(r[i]/a.SIDE)
    return dict(separable=True, count=len(q), lowest_cycles_per_um=f, lowest_wave=q[i].tolist(),
                sine_area_ratio=a.continuum(f, rms_nm*math.sqrt(2)/1000))


def run_condition(settings, c, construct, seeds=None):
    how, k, sd = c['acquisition'], int(c['assumed_modes']), float(c['noise_sd_nm'])
    scan = scan_tuple(c, a.SIDE)
    rungs = ladder(scan)
    extras = [s for r in rungs.values() for s in r[len(scan):]]
    every = list(scan)+extras                # one noise draw per physical scan, shared by the rungs
    surfaces, rows, scans = [], [], []
    for seed in (settings['seeds'] if seeds is None else seeds):
        waves, cos, sin = construct.terms(settings, c, seed)
        true = reference(waves, cos, sin)
        outside = np.hypot(*waves.T) > k*(1+1e-12)
        power = cos**2+sin**2
        info = dict(condition=c['id'], seed=seed, **true,
                    power_outside_assumed=float(power[outside].sum()/power.sum()),
                    highest_wave=float(np.hypot(*waves.T).max()))
        mesh = mesh_reference(waves, cos, sin)
        info['mesh_512'], info['mesh_512_opposite'] = mesh
        surfaces.append(info)
        data = {}
        for i, (pitch, origin) in enumerate(every):
            z = sample(waves, cos, sin, how, pitch, origin)
            z = z+np.asarray(construct.noise(settings, c, seed, i, len(z)), float)/1000
            data[pitch, origin] = z
            scans.append(dict(condition=c['id'], seed=seed, scan_index=i, pitch_um=pitch, origin_um=origin,
                              acquisition=how, noise_sd_nm=sd, **a.scan_record(z, pitch)))
        for name, rung in rungs.items():
            d = a.recover(np.concatenate([data[s] for s in rung]), sd, k, how, rung)
            error = None if d['ratio'] is None else d['ratio']/true['true_ratio']-1
            rows.append(dict(condition=c['id'], seed=seed, rung=name, true_ratio=true['true_ratio'], rel_error=error,
                             **d))
    hidden = {name: describe_hidden(k, how, rung, float(c['rms_nm'])) for name, rung in rungs.items()}
    return dict(surfaces=surfaces, rows=rows, scans=scans, hidden=hidden,
                rungs={n: [list(s) for s in r] for n, r in rungs.items()})


def tally(rows):
    t = a.tally(rows)
    t['interval_95'] = a.wilson(t['within_budget'], t['resolved']) if t['resolved'] else None
    return t


def inside(c):
    """The stated assumption covers the surface. Decided from the settings, not from results."""
    return c['surface_modes_K'] <= c['assumed_modes'] and c['added_component'] is None


def verdict(claims, t):
    if not claims:
        return 'no accuracy claim'
    if not t['resolved']:
        return 'nothing resolved'
    return 'met' if t['within_budget'] >= SHARE*t['resolved'] else 'failed'


def summarize(settings, parts):
    out = []
    for c, p in zip(settings['conditions'], parts):
        rungs = {}
        for name, scan in p['rungs'].items():
            t = tally([r for r in p['rows'] if r['rung'] == name])
            rungs[name] = dict(scans=scan, verdict=verdict(inside(c), t), hidden=p['hidden'][name], **t)
        s = p['surfaces']
        out.append(dict(id=c['id'], role=c['role'], surface_modes=c['surface_modes_K'],
                        assumed_modes=c['assumed_modes'], acquisition=c['acquisition'],
                        noise_sd_nm=c['noise_sd_nm'], rms_nm=c['rms_nm'], added_component=c['added_component'],
                        inside_assumption=inside(c), surfaces=len(s),
                        true_ratio=[min(x['true_ratio'] for x in s), max(x['true_ratio'] for x in s)],
                        power_outside_assumed=max(x['power_outside_assumed'] for x in s),
                        mesh_worst_gap=max(abs(x[m]/x['true_ratio']-1) for x in s
                                           for m in ('mesh_512', 'mesh_512_opposite')),
                        rungs=rungs))
    rows = [(c, r) for c, p in zip(settings['conditions'], parts) for r in p['rows']]
    pooled = {name: {label: tally([r for c, r in rows if r['rung'] == name and inside(c) == flag])
                     for label, flag in (('inside', True), ('outside', False))
                     if any(r['rung'] == name and inside(c) == flag for c, r in rows)} for name in RUNGS}
    return dict(conditions=out, pooled=pooled)


def arc_area(f, amplitude=a.A, order=200):
    """Area ratio of a sine by Gauss-Legendre over a quarter period, independent of alias.quadrature."""
    x, w = np.polynomial.legendre.leggauss(order)
    t = (x+1)*math.pi/4
    return float((w*np.sqrt(1+(2*math.pi*f*amplitude*np.cos(t))**2)).sum()/2)


def pair_checks():
    """The named pair with shifted origins, pixel averaging and denser scans. Not blinded."""
    slow, fast = a.PAIR
    n = np.arange(17.)

    def gap(u, v, how='point', pitch=1.):
        return float(np.max(np.abs(a.gain(u[0], how, pitch)*a.height(u[2], u[0], u[1])
                                   - a.gain(v[0], how, pitch)*a.height(v[2], v[0], v[1]))))
    base = (slow, a.PHASE)
    out = dict(area=[dict(frequency=f, gauss_legendre=arc_area(f), adaptive_simpson=a.quadrature(f),
                          elliptic=a.continuum(f)) for f in a.PAIR],
               max_difference_um=gap((*base, n), (fast, a.PHASE, n)), shifted=[], refined=[], pixel=[])
    for s in (0., .1, .25, .5, .75):
        x, phase = s+n, a.PHASE-2*math.pi*s
        out['shifted'].append(dict(
            origin_um=s, same_phase_difference_um=gap((*base, x), (fast, a.PHASE, x)),
            restoring_phase_rad=phase % (2*math.pi), restored_difference_um=gap((*base, x), (fast, phase, x)),
            # the wave that copies the shifted scan, asked about the scan at origin 0
            restored_at_origin_0_um=gap((*base, n), (fast, phase, n))))
    for p in (1., .5, .25, .125):
        x = np.arange(round(16/p)+1)*p
        out['refined'].append(dict(pitch_um=p, samples=len(x), pair_difference_um=gap((*base, x), (fast, a.PHASE, x)),
                                   partner_cycles_per_um=slow+1/p,
                                   partner_difference_um=gap((*base, x), (slow+1/p, a.PHASE, x)),
                                   partner_area_ratio=a.continuum(slow+1/p)))
        g = [float(a.gain(f, 'pixel', p)) for f in a.PAIR]
        out['pixel'].append(dict(pitch_um=p, gains=g, pair_difference_um=gap((*base, x), (fast, a.PHASE, x), 'pixel', p)))
    return out


def load_construct(path):
    spec = importlib.util.spec_from_file_location('construct', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path, rows):
    with path.open('w', newline='') as stream:
        w = csv.DictWriter(stream, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--settings', type=Path, default=HERE/'blind-settings.json')
    ap.add_argument('--construct', type=Path, default=HERE/'construct.py')
    ap.add_argument('--out', type=Path, default=HERE/'blind')
    args = ap.parse_args(argv)
    settings = json.loads(args.settings.read_text())
    a.SIDE = float(settings['footprint_um'])
    a.model.cache_clear()
    a.gradients.cache_clear()
    construct = load_construct(args.construct)
    parts = []
    for c in settings['conditions']:
        parts.append(run_condition(settings, c, construct))
        print(c['id'], {n: f"{t['resolved']} resolved" for n, t in
                        ((n, tally([r for r in parts[-1]['rows'] if r['rung'] == n])) for n in parts[-1]['rungs'])},
              flush=True)
    result = dict(source='simulated', units=dict(length='um', noise='nm', rms='nm', wave='cycles per footprint',
                                                 area_ratio='1'),
                  footprint_um=a.SIDE, rule=dict(budget=a.BUDGET, share=SHARE), pair=pair_checks(), **summarize(settings, parts))
    args.out.mkdir(exist_ok=True)
    a.write(args.out/'results.json', json.dumps(result, indent=1, allow_nan=False)+'\n')
    for name in ('surfaces', 'rows', 'scans'):
        table(args.out/f'{name}.csv', [r for p in parts for r in p[name]])
    return result


if __name__ == '__main__':
    main()

"""Surfaces that leave identical samples, and when an area can be recovered at all. Writes alias/.

Lengths in micrometres, noise in nanometres, frequencies in cycles per micrometre.
Area ratios are geometric area over footprint. Nothing here measures electrical access.

    python alias.py                      evaluation, resumable
    python alias.py --rows FILE          also write one line per simulation
    python alias.py --part 2             only one of the four surface bands
    python alias.py --development 4      a small run on development seeds, nothing written to alias/
"""
import argparse
import csv
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from phase import interpolate, mean_factor
from texture import area

HERE = Path(__file__).resolve().parent
OUT = HERE/'alias'
SIDE, RMS = 16., .25                    # µm
A = RMS*math.sqrt(2)
PAIR = (.125, 1.125)                    # cycles/µm
PHASE = .7                              # rad
PITCH = 1.                              # µm
BLUR = .16                              # µm, Gaussian SD, taken as calibrated
MODES = (4, 7, 9, 14)                   # bandwidth in cycles per footprint: 0.25 to 0.875 cycles/µm
ACQUISITIONS = ('point', 'pixel', 'blur')
SCANS = {'one 1 um scan': ((1., 0.),),
         'plus 0.5 um scan': ((1., 0.), (.5, 0.)),
         'plus 0.25 um shifted': ((1., 0.), (1., .25))}     # origin along x and y
NOISE = (0., 1., 5., 20., 80.)          # nm
SURFACES = 48                           # per band
SEEDS, NOISE_SEED = 8210000, 8230000
DEV_SEEDS, DEV_NOISE_SEED = 82000, 82900
# decision rule
RANK = 1e-6                             # smallest over largest singular value
RESIDUAL_FACTOR, RESIDUAL_FLOOR = 1.5, 1.   # residual limit in noise SDs, plus nm
NOISE_SHARE = .01                       # relative area that noise may add
BUDGET = .02                            # relative area error of a resolved value
GRID = 64                               # nodes per side for reconstructed gradients


# ---- one dimension: the pair ----

def height(x, f, phase=PHASE, amplitude=A):
    return amplitude*np.sin(2*np.pi*f*np.asarray(x)+phase)


def gain(f, how, width=PITCH):
    """Transfer of the acquisition kernel at frequency f."""
    if how == 'point':
        return np.ones_like(np.asarray(f, float))
    if how == 'pixel':
        return np.sinc(np.asarray(f)*width)
    if how == 'blur':
        return np.exp(-2*(np.pi*BLUR*np.asarray(f))**2)
    raise ValueError('Unknown acquisition')


def adaptive(f, a, b, tol):
    """Adaptive Simpson."""
    def step(a, b, fa, fm, fb, whole, tol, depth):
        m = (a+b)/2
        l, r = f((a+m)/2), f((m+b)/2)
        left, right = (m-a)/6*(fa+4*l+fm), (b-m)/6*(fm+4*r+fb)
        if depth > 3 and (abs(left+right-whole) <= 15*tol or depth > 40):
            return left+right+(left+right-whole)/15
        return step(a, m, fa, l, fm, left, tol/2, depth+1)+step(m, b, fm, r, fb, right, tol/2, depth+1)
    fa, fm, fb = f(a), f((a+b)/2), f(b)
    return step(a, b, fa, fm, fb, (b-a)/6*(fa+4*fm+fb), tol, 0)


def quadrature(f, amplitude=A):
    """Area ratio from the derivative of the continuous sine, over one period."""
    k = 2*np.pi*f*amplitude
    return adaptive(lambda t: math.hypot(1, k*math.cos(2*math.pi*t)), 0., 1., 1e-11)


def continuum(f, amplitude=A):
    return mean_factor(2*np.pi*f*amplitude)


def positions(scans):
    """Sample positions of a line scan, each scan with both ends of the footprint."""
    return [o+np.arange(round(SIDE/p)+1)*p for p, o in scans]


def seen(f, phase, scans, how='point', amplitude=A):
    return np.concatenate([gain(f, how, p)*height(x, f, phase, amplitude)
                           for (p, _), x in zip(scans, positions(scans))])


def difference(a, b, scans, how='point'):
    """Largest sample difference in µm between two waves given as (frequency, phase)."""
    return float(np.max(np.abs(seen(*a, scans, how)-seen(*b, scans, how))))


def pair_study():
    base, other = (PAIR[0], PHASE), (PAIR[1], PHASE)
    single = SCANS['one 1 um scan']
    out = dict(frequencies=list(PAIR), phase_rad=PHASE, rms_um=RMS, pitch_um=PITCH, samples=17,
               max_difference_um=difference(base, other, single),
               ratio_quadrature=[quadrature(f) for f in PAIR], ratio_elliptic=[continuum(f) for f in PAIR])
    out['ratio_mesh'] = []
    for n in (512, 1024, 2048, 4096):
        out['ratio_mesh'].append(dict(pitch_um=SIDE/n, ratios=[float(np.hypot(1, np.diff(height(
            np.arange(n+1)*SIDE/n, f))/(SIDE/n)).mean()) for f in PAIR]))
    out['acquisition'] = []
    for how in ACQUISITIONS:
        g = gain(np.array(PAIR), how)
        need = float(A*g[0]/g[1])       # amplitude the fast wave needs to copy the slow one
        out['acquisition'].append(dict(
            acquisition=how, gains=g.tolist(), max_difference_um=difference(base, other, single, how),
            rms_needed_to_copy_um=abs(need)/math.sqrt(2), ratio_of_copy=continuum(PAIR[1], need),
            copy_difference_um=float(np.max(np.abs(gain(PAIR[0], how)*height(np.arange(17), PAIR[0])
                                                    - g[1]*height(np.arange(17), PAIR[1], PHASE, need))))))
    out['scans'] = []
    # 1 - f with the mirrored phase copies the slow wave at 1 µm, and so does f + any integer
    partners = {'one 1 um scan': (1-PAIR[0], math.pi-PHASE), 'plus 0.5 um scan': (2-PAIR[0], math.pi-PHASE),
                'plus 0.25 um shifted': (4-PAIR[0], math.pi-PHASE)}
    for name, scans in SCANS.items():
        f, q = partners[name]
        out['scans'].append(dict(scan=name, pair_difference_um=difference(base, other, scans),
                                 surviving_frequency=f, surviving_difference_um=difference(base, (f, q), scans),
                                 surviving_ratio=continuum(f)))
    out['zero_variance'] = []
    for f, q in ((1., 0.), (.5, 0.), (2., 0.)):
        z = height(np.arange(16), f, q)
        out['zero_variance'].append(dict(frequency=f, sampled_rms_um=float(z.std()), true_rms_um=RMS,
                                         true_ratio=continuum(f), sample_ratio=float(np.hypot(1, np.diff(z)).mean())))
    fine = np.arange(16*16+1)/16
    out['interpolation'] = []
    for f in PAIR:
        z = height(np.arange(16), f)[None]
        smooth = interpolate(z, 16)[0]
        smooth = np.append(smooth, smooth[0])
        lines = np.interp(fine, np.arange(17), np.append(z[0], z[0, 0]))
        out['interpolation'].append(dict(frequency=f, true=continuum(f),
                                         fourier=float(np.hypot(1, np.diff(smooth)*16).mean()),
                                         straight_lines=float(np.hypot(1, np.diff(lines)*16).mean()),
                                         samples_only=float(np.hypot(1, np.diff(np.append(z[0], z[0, 0]))).mean())))
    out['recoverability'] = []
    # the same pair as surfaces: 2 and 18 cycles across the footprint, extruded along y
    for f in PAIR:
        cycles = round(f*SIDE)
        for assumed in (None, 4, 14):
            for name, scan in SCANS.items():
                x = [nodes(p, o)[:, 0] for p, o in scan]
                z = np.concatenate([height(v, f) for v in x])
                d = recover(z, 0., assumed, 'point', scan)
                out['recoverability'].append(dict(
                    frequency=f, cycles=cycles, assumed_modes=assumed, scan=name, true=continuum(f),
                    **{a: d[a] for a in ('status', 'reason', 'ratio')}))
    return out


def rotated_study():
    """The pair turned against a square grid, and a pair that does coincide at an angle."""
    j, i = np.indices((17, 17))*PITCH

    def plane(kx, ky):
        return A*np.sin(2*np.pi*(kx*i+ky*j)+PHASE)

    def mesh(kx, ky, n, reverse):
        y, x = np.indices((n+1, n+1))*(SIDE/n)
        return float(area(A*np.sin(2*np.pi*(kx*x+ky*y)+PHASE), SIDE/n, reverse)/SIDE**2)

    out = dict(turned=[], oblique=[])
    for degrees in (0, 30, 45, 90):
        c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
        out['turned'].append(dict(degrees=degrees, max_difference_um=float(np.max(np.abs(
            plane(PAIR[0]*c, PAIR[0]*s)-plane(PAIR[1]*c, PAIR[1]*s))))))
    base = (3/16, 4/16)
    for kx, ky in (base, (base[0]+1, base[1])):
        out['oblique'].append(dict(cycles_per_um=[kx, ky], degrees=math.degrees(math.atan2(ky, kx)),
                                   ratio=continuum(math.hypot(kx, ky)),
                                   max_difference_um=float(np.max(np.abs(plane(kx, ky)-plane(*base)))),
                                   mesh=[dict(pitch_um=SIDE/n, forward=mesh(kx, ky, n, False),
                                              opposite=mesh(kx, ky, n, True)) for n in (16, 256, 512, 1024)]))
    return out


# ---- two dimensions: recoverability ----

def modes(k):
    """One of each pair ±(kx, ky) with 0 < |k| ≤ k cycles per footprint."""
    return np.array([(x, y) for y in range(k+1) for x in range(-k, k+1)
                     if (y > 0 or x > 0) and x*x+y*y <= k*k])


def nodes(pitch, origin):
    n = round(SIDE/pitch)
    t = origin+np.arange(n)*pitch
    x, y = np.meshgrid(t, t)
    return np.column_stack([x.ravel(), y.ravel()])


def design(k, how, scan):
    """Samples as a linear function of (mean, cosine amplitudes, sine amplitudes)."""
    m = modes(k)
    rows = []
    for pitch, origin in scan:
        angle = 2*np.pi/SIDE*nodes(pitch, origin) @ m.T
        if how == 'pixel':
            h = np.sinc(m[:, 0]*pitch/SIDE)*np.sinc(m[:, 1]*pitch/SIDE)
        else:
            h = gain(np.hypot(*m.T)/SIDE, how)
        rows.append(np.column_stack([np.ones(len(angle)), np.cos(angle)*h, np.sin(angle)*h]))
    return np.vstack(rows)


@lru_cache(maxsize=None)
def gradients(k, n=GRID):
    """Matrices giving dz/dx and dz/dy on an n × n grid from the amplitudes."""
    m = modes(k)
    angle = 2*np.pi/SIDE*nodes(SIDE/n, 0.) @ m.T
    w = 2*np.pi*m/SIDE
    return [np.column_stack([np.zeros(len(angle)), -np.sin(angle)*w[:, a], np.cos(angle)*w[:, a]]) for a in (0, 1)]


class Model:
    """What one bandwidth assumption and one acquisition can recover."""

    def __init__(self, k, how, scan):
        self.phi = design(k, how, scan)
        u, s, vt = np.linalg.svd(self.phi, full_matrices=False)
        self.full = self.phi.shape[0] >= self.phi.shape[1] and s[-1] >= RANK*s[0]
        self.dof = self.phi.shape[0]-self.phi.shape[1]
        if not self.full:
            return
        self.inverse = (vt.T/s) @ u.T
        self.gx, self.gy = gradients(k)
        # covariance of the two slopes at every node, per unit noise variance
        wx, wy = self.gx @ (vt.T/s), self.gy @ (vt.T/s)
        xx, yy, xy = (wx*wx).sum(1), (wy*wy).sum(1), (wx*wy).sum(1)
        a = np.sqrt(xx)
        b = np.divide(xy, a, out=np.zeros_like(a), where=a > 0)
        self.spread = a, b, np.sqrt(np.maximum(yy-b*b, 0))

    def decide(self, samples, noise_nm):
        """samples: one column per scan of a surface. Returns one record per column."""
        samples = np.atleast_2d(samples.T).T
        noise = np.broadcast_to(noise_nm, samples.shape[1])
        blank = dict(status='unresolved', ratio=None, noise_adds=None, residual_nm=None)
        if not self.full:
            return [dict(blank, reason='aliases within the band') for _ in noise]
        c = self.inverse @ samples
        residual = (np.sqrt(((samples-self.phi @ c)**2).sum(0)/self.dof)*1000 if self.dof > 0
                    else np.full(len(noise), np.nan))
        gx, gy = self.gx @ c, self.gy @ c
        ratio = np.sqrt(1+gx**2+gy**2).mean(0)
        t, w = np.polynomial.hermite_e.hermegauss(5)
        w = w/w.sum()
        out = []
        for i, sd in enumerate(noise):
            r = dict(blank, ratio=float(ratio[i]), residual_nm=None if self.dof <= 0 else float(residual[i]))
            if self.dof > 0 and residual[i] > RESIDUAL_FACTOR*sd+RESIDUAL_FLOOR:
                out.append(dict(r, reason='samples contradict the bandwidth'))
                continue
            added = 0.
            if sd > 0:
                l11, l21, l22 = (v*sd/1000 for v in self.spread)
                for a, p in zip(t, w):
                    for b, q in zip(t, w):
                        added += p*q*float(np.sqrt(1+(gx[:, i]+l11*a)**2+(gy[:, i]+l21*a+l22*b)**2).mean())
                added -= float(ratio[i])
            r['noise_adds'] = added/float(ratio[i])
            if r['noise_adds'] > NOISE_SHARE:
                out.append(dict(r, reason='noise would add too much area'))
            else:
                out.append(dict(r, status='resolved', reason=''))
        return out


@lru_cache(maxsize=None)
def model(k, how, scan):
    return Model(k, how, scan)


def recover(samples, noise_nm, bandwidth_modes, how, scan):
    """The whole test for one surface. Without a bandwidth nothing is resolved."""
    if bandwidth_modes is None:
        return dict(status='unresolved', reason='no sampling assumption', ratio=None, noise_adds=None, residual_nm=None)
    return model(bandwidth_modes, how, scan).decide(np.asarray(samples, float), noise_nm)[0]


def surface(seed, k):
    """A random surface with a flat spectrum up to k cycles per footprint and 250 nm RMS."""
    a = np.random.default_rng(seed).standard_normal(2*len(modes(k)))
    return np.r_[0, a*RMS/math.sqrt((a*a).sum()/2)]


def on_grid(c, k, n):
    """Heights and gradients of one surface on an n × n periodic grid, by FFT."""
    m = modes(k)
    half = len(m)
    f = np.zeros((n, n), complex)
    value = (c[1:half+1]-1j*c[half+1:])/2
    f[m[:, 1] % n, m[:, 0] % n] = value
    f[-m[:, 1] % n, -m[:, 0] % n] = value.conj()
    w = 2j*np.pi*np.fft.fftfreq(n, SIDE/n)
    return [np.fft.ifft2(g).real*n*n for g in (f, f*w, f*w[:, None])]


def truth(c, k):
    z, gx, gy = on_grid(c, k, 512)
    out = dict(rms_nm=float(z.std()*1000), slope_rms=float(np.sqrt((gx**2+gy**2).mean())),
               true_ratio=float(np.sqrt(1+gx**2+gy**2).mean()))
    for n in (128, 256, 512):
        closed = np.pad(z[::512//n, ::512//n], ((0, 1), (0, 1)), mode='wrap')
        out[f'mesh_{n}'] = float(area(closed, SIDE/n)/SIDE**2)
        out[f'mesh_{n}_opposite'] = float(area(closed, SIDE/n, True)/SIDE**2)
    return out


def scan_record(samples, pitch):
    """What a triangulation of one scan reports, edges wrapped because the surfaces are periodic."""
    n = round(SIDE/pitch)
    z = samples.reshape(n, n)
    closed = np.pad(z, ((0, 1), (0, 1)), mode='wrap')
    dx, dy = np.diff(closed, axis=1)[:-1], np.diff(closed, axis=0)[:, :-1]
    return dict(rms_nm=float(z.std()*1000), slope_rms=float(np.sqrt((dx**2+dy**2).mean())/pitch),
                area_forward=float(area(closed, pitch)/SIDE**2), area_opposite=float(area(closed, pitch, True)/SIDE**2))


def fourier_ratio(samples):
    """Negative control. Interpolate the 16 × 16 point samples sixteenfold and triangulate."""
    z = interpolate(samples.reshape(16, 16), 16)
    z = interpolate(z.T, 16).T
    return float(area(np.pad(z, ((0, 1), (0, 1)), mode='wrap'), SIDE/256)/SIDE**2)


def evaluate_band(index, count, seed_block, noise_block):
    """Every assumption, acquisition, scan and noise level for the surfaces of one band."""
    k = MODES[index]
    seeds = [seed_block+1000*index+i for i in range(count)]
    coefficients = np.column_stack([surface(s, k) for s in seeds])
    info = [dict(seed=s, band_modes=k, **truth(coefficients[:, i], k),
                 interpolated_ratio=fourier_ratio(design(k, 'point', SCANS['one 1 um scan']) @ coefficients[:, i]))
            for i, s in enumerate(seeds)]
    rows, scans = [], []
    for j, (name, scan) in enumerate(SCANS.items()):
        sizes = [round(SIDE/p)**2 for p, _ in scan]
        total = sum(sizes)
        # paired: the same draw for every acquisition and assumption
        draws = np.stack([np.stack([np.random.default_rng([noise_block, s, j, q]).standard_normal(total)
                                    for s in seeds], axis=1) for q in range(len(NOISE))], axis=2)
        for how in ACQUISITIONS:
            clean = design(k, how, scan) @ coefficients
            samples = np.concatenate([clean+draws[:, :, q]*sd/1000 for q, sd in enumerate(NOISE)], axis=1)
            noise = np.repeat(NOISE, count)
            records = []
            start = 0
            for (pitch, origin), size in zip(scan, sizes):
                records.append([dict(pitch_um=pitch, origin_um=origin, **scan_record(samples[start:start+size, c], pitch))
                                for c in range(samples.shape[1])])
                start += size
            for c in range(samples.shape[1]):
                for r in records:
                    scans.append(dict(seed=seeds[c % count], acquisition=how, scan=name,
                                      noise_nm=float(noise[c]), **r[c]))
            for assumed in MODES:
                for c, d in enumerate(model(assumed, how, scan).decide(samples, noise)):
                    true = info[c % count]['true_ratio']
                    error = None if d['ratio'] is None else d['ratio']/true-1
                    rows.append(dict(seed=seeds[c % count], band_modes=k, assumed_modes=assumed, acquisition=how,
                                     scan=name, noise_nm=float(noise[c]), true_ratio=true, rel_error=error, **d))
    # control: pixel averages of the in-band surfaces read as if they were point samples
    wrong = []
    for name, scan in SCANS.items():
        clean = design(k, 'pixel', scan) @ coefficients
        for c, d in enumerate(model(k, 'point', scan).decide(clean, 0.)):
            wrong.append(dict(seed=seeds[c], band_modes=k, scan=name, status=d['status'],
                              rel_error=None if d['ratio'] is None else d['ratio']/info[c]['true_ratio']-1))
    return dict(surfaces=info, rows=rows, scans=scans, uncalibrated=wrong)


def wilson(good, n):
    z, p = 1.959964, good/n
    mid, half = p+z*z/(2*n), z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return [max(0., (mid-half)/(1+z*z/n)), min(1., (mid+half)/(1+z*z/n))]


def tally(rows):
    resolved = [r for r in rows if r['status'] == 'resolved']
    good = sum(abs(r['rel_error']) <= BUDGET for r in resolved)
    out = dict(simulations=len(rows), resolved=len(resolved), unresolved=len(rows)-len(resolved),
               within_budget=good, false_resolutions=len(resolved)-good)
    for reason in ('aliases within the band', 'samples contradict the bandwidth', 'noise would add too much area'):
        out[reason] = sum(r['reason'] == reason for r in rows)
    out['fraction_within'] = good/len(resolved) if resolved else None
    out['worst_error'] = max(abs(r['rel_error']) for r in resolved) if resolved else None
    return out


def summarize(parts):
    rows = [r for p in parts for r in p['rows']]
    key = ('band_modes', 'assumed_modes', 'acquisition', 'scan', 'noise_nm')
    groups = {}
    for r in rows:
        groups.setdefault(tuple(r[k] for k in key), []).append(r)
    cells = []
    for g, v in groups.items():
        t = tally(v)
        cells.append(dict(zip(key, g), in_band=g[0] <= g[1], **t,
                          interval_95=wilson(t['within_budget'], t['resolved']) if t['resolved'] else None))
    claiming = [c for c in cells if c['in_band'] and c['resolved']]
    short = [c for c in claiming if c['fraction_within'] < .95]
    matched = [c for c in cells if c['band_modes'] == c['assumed_modes']]
    by = [dict(assumed_modes=k, scan=s, **tally([r for r in rows if r['band_modes'] <= k and r['assumed_modes'] == k
                                                 and r['scan'] == s])) for k in MODES for s in SCANS]
    info = [s for p in parts for s in p['surfaces']]
    errors = [np.array([[s[f'mesh_{n}'+d]/s['true_ratio']-1 for d in ('', '_opposite')] for s in info])
              for n in (128, 256, 512)]
    reference = dict(
        mesh_worst_error={str(n): float(np.abs(e).max()) for n, e in zip((128, 256, 512), errors)},
        mesh_error_factor=[float(f((np.abs(errors[i])/np.abs(errors[i+1])))) for i in (0, 1) for f in (np.min, np.max)],
        diagonal_gap_512=max(abs(s['mesh_512']-s['mesh_512_opposite']) for s in info))
    interpolation = []
    for k in MODES:
        e = np.array([s['interpolated_ratio']/s['true_ratio']-1 for s in info if s['band_modes'] == k])
        if len(e):
            interpolation.append(dict(band_modes=k, surfaces=len(e), within_budget=int((abs(e) <= BUDGET).sum()),
                                      least_error=float(e.min()), greatest_error=float(e.max())))
    wrong = [w for p in parts for w in p['uncalibrated']]
    uncalibrated = [dict(band_modes=k, scan=s, **{a: b for a, b in tally([dict(w, reason='') for w in wrong
                    if w['band_modes'] == k and w['scan'] == s]).items()
                    if a in ('simulations', 'resolved', 'within_budget', 'false_resolutions', 'worst_error')})
                    for k in MODES for s in SCANS if any(w['band_modes'] == k for w in wrong)]
    return dict(in_band=tally([r for r in rows if r['band_modes'] <= r['assumed_modes']]),
                matched_band=tally([r for r in rows if r['band_modes'] == r['assumed_modes']]),
                out_of_band=tally([r for r in rows if r['band_modes'] > r['assumed_modes']]),
                in_band_cells=sum(c['in_band'] for c in cells), in_band_cells_claiming=len(claiming),
                in_band_cells_below_95=len(short),
                lowest_cell_fraction=min((c['fraction_within'] for c in claiming), default=None),
                matched_cells_claiming=sum(bool(c['resolved']) for c in matched),
                by_assumption_and_scan=by, reference=reference, interpolation=interpolation,
                uncalibrated=uncalibrated, cells=cells)


def write(path, text):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(text)
    tmp.replace(path)


def table(path, rows):
    with path.open('w', newline='') as stream:
        w = csv.DictWriter(stream, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def band(index, count, seed_block, noise_block):
    """One resumable part, keyed by the code and the settings."""
    code = b''.join((HERE/f).read_bytes() for f in ('alias.py', 'phase.py', 'texture.py'))
    key = hashlib.sha256(code+repr((index, count, seed_block, noise_block)).encode()).hexdigest()[:16]
    folder = HERE/'.check-alias'
    folder.mkdir(exist_ok=True)
    path = folder/f'band{index}-{key}.json'
    if path.exists():
        return json.loads(path.read_text())
    part = evaluate_band(index, count, seed_block, noise_block)
    write(path, json.dumps(part, allow_nan=False))
    return part


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', type=int, choices=range(len(MODES)))
    ap.add_argument('--development', type=int, metavar='SURFACES')
    ap.add_argument('--rows', type=Path)
    a = ap.parse_args(argv)
    count, seeds, noise = ((a.development, DEV_SEEDS, DEV_NOISE_SEED) if a.development
                           else (SURFACES, SEEDS, NOISE_SEED))
    which = range(len(MODES)) if a.part is None else [a.part]
    parts = [band(i, count, seeds, noise) for i in which]
    if a.rows:
        table(a.rows, [r for p in parts for r in p['rows']])
    if a.part is not None:
        return None
    summary = summarize(parts)
    if a.development:
        return summary
    from alias_page import build
    OUT.mkdir(exist_ok=True)
    result = dict(source='simulated', units=dict(length='um', noise='nm', frequency='cycles per um', area_ratio='1'),
                  settings=dict(footprint_um=SIDE, rms_um=RMS, bandwidth_modes=list(MODES), acquisitions=list(ACQUISITIONS),
                                blur_sd_um=BLUR, scans={k: [list(q) for q in v] for k, v in SCANS.items()},
                                noise_nm=list(NOISE), surfaces_per_band=count, first_seed=seeds, noise_seed=noise,
                                rank=RANK, residual_factor=RESIDUAL_FACTOR, residual_floor_nm=RESIDUAL_FLOOR,
                                noise_share=NOISE_SHARE, budget=BUDGET),
                  pair=pair_study(), rotated=rotated_study(), evaluation=summary)
    write(OUT/'results.json', json.dumps(result, indent=1, allow_nan=False)+'\n')
    table(OUT/'surfaces.csv', [s for p in parts for s in p['surfaces']])
    table(OUT/'scans.csv', [s for p in parts for s in p['scans'] if s['noise_nm'] == 0 and s['acquisition'] == 'point'])
    build(result)
    return summary


if __name__ == '__main__':
    s = main()
    if s:
        print(json.dumps({k: s[k] for k in ('in_band', 'matched_band', 'out_of_band', 'in_band_cells_claiming',
                                            'in_band_cells_below_95', 'lowest_cell_fraction', 'reference')}, indent=1))

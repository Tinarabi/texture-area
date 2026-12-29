"""Recalculates the primary runs of blind/ without alias.py's surfaces, matrices or decision code.

    python verify.py

Own construction from the settings' formulas, own design matrix in complex form, QR in place of
SVD, FFT quadrature for the reference area, and the noise prediction from the fitted covariance.
The noise draws are taken from construct.py, so both paths see the same scans.
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
import construct

HERE = Path(__file__).resolve().parent


def half_plane(k):
    return [(x, y) for y in range(k+1) for x in range(-k, k+1) if (y > 0 or x > 0) and x*x+y*y <= k*k]


def surface(c, seed, side):
    m = half_plane(c['surface_modes_K'])
    a = np.random.default_rng(seed).standard_normal(2*len(m))
    p = c['parameters']
    for j, v in enumerate(m):
        r = math.hypot(*v)
        w = 1.
        if 'beta' in p:
            w = r**-p['beta']
        elif 'm0' in p:
            w = math.exp(-(r-p['m0'])**2/(2*p['width']**2))
        a[j] *= w
        a[len(m)+j] *= w
    a *= c['rms_nm']/1000/math.sqrt(sum(a*a)/2)
    # complex amplitudes: z = Re sum C exp(2 pi i m.x / side)
    amp = {v: a[j]-1j*a[len(m)+j] for j, v in enumerate(m)}
    extra = c['added_component']
    if extra:
        theta = np.random.default_rng([seed, 1]).uniform(0, 2*math.pi)
        v = (extra['kx'], extra['ky'])
        amp[v] = amp.get(v, 0)-1j*math.sqrt(2)*extra['ripple_rms_nm']/1000*np.exp(1j*theta)
    return amp


def reference(amp, side, n=512):
    f = np.zeros((3, n, n), complex)
    for (x, y), v in amp.items():
        for i, factor in enumerate((1, 2j*math.pi*x/side, 2j*math.pi*y/side)):
            f[i, y % n, x % n] += v*factor
    z, gx, gy = (np.fft.ifft2(g).real*n*n for g in f)
    return float(np.sqrt(1+gx**2+gy**2).mean())


def kernel(x, y, how, pitch, side):
    if how == 'pixel':
        return float(np.sinc(x*pitch/side)*np.sinc(y*pitch/side))
    if how == 'point':
        return 1.
    return math.exp(-2*(math.pi*.16*math.hypot(x, y)/side)**2)


def waves_at(modes, how, pitch, origin, side):
    t = origin+np.arange(round(side/pitch))*pitch
    y, x = (g.ravel() for g in np.meshgrid(t, t, indexing='ij'))
    return np.column_stack([kernel(u, v, how, pitch, side)*np.exp(2j*math.pi*(u*x+v*y)/side) for u, v in modes])


class Fit:
    def __init__(self, k, how, scan, side):
        m = half_plane(k)
        e = np.vstack([waves_at(m, how, p, o, side) for p, o in scan])
        self.phi = np.column_stack([np.ones(len(e)), e.real, -e.imag])      # mean, Re C, Im C
        rows, cols = self.phi.shape
        self.full = rows >= cols
        if self.full:
            q, r = np.linalg.qr(self.phi)
            s = np.linalg.svd(r, compute_uv=False)
            self.full = s[-1] >= 1e-6*s[0]
        if not self.full:
            return
        self.solve = np.linalg.solve(r, q.T)
        t = np.arange(64)*side/64
        y, x = (g.ravel() for g in np.meshgrid(t, t, indexing='ij'))
        e = np.column_stack([np.exp(2j*math.pi*(u*x+v*y)/side) for u, v in m])
        self.slopes = []
        for axis in (0, 1):
            d = e*np.array([2j*math.pi*v[axis]/side for v in m])
            self.slopes.append(np.column_stack([np.zeros(len(x)), d.real, -d.imag]))
        wx, wy = (g @ self.solve for g in self.slopes)
        self.cov = (wx*wx).sum(1), (wx*wy).sum(1), (wy*wy).sum(1)

    def decide(self, z, sd_nm):
        """(status, reason, ratio)."""
        if not self.full:
            return 'unresolved', 'aliases within the band', None
        c = self.solve @ z
        gx, gy = (g @ c for g in self.slopes)
        ratio = float(np.sqrt(1+gx**2+gy**2).mean())
        dof = self.phi.shape[0]-self.phi.shape[1]
        if dof > 0:
            residual = math.sqrt(((z-self.phi @ c)**2).sum()/dof)*1000
            if residual > 1.5*sd_nm+1:
                return 'unresolved', 'samples contradict the bandwidth', ratio
        xx, xy, yy = (v*(sd_nm/1000)**2 for v in self.cov)
        a = np.sqrt(xx)
        b = xy/a
        d = np.sqrt(np.maximum(yy-b*b, 0))
        node, weight = np.polynomial.hermite_e.hermegauss(5)
        weight = weight/weight.sum()
        noisy = sum(w*v*np.sqrt(1+(gx+a*p)**2+(gy+b*p+d*q)**2).mean()
                    for p, w in zip(node, weight) for q, v in zip(node, weight))
        if sd_nm > 0 and noisy/ratio-1 > .01:
            return 'unresolved', 'noise would add too much area', ratio
        return 'resolved', '', ratio


def primary(settings, c, seeds):
    side, k, how, sd = settings['footprint_um'], c['assumed_modes'], c['acquisition'], c['noise_sd_nm']
    scan = [(s['pitch_um'], s['origin_um']) for s in c['scans']]
    fit = Fit(k, how, scan, side)
    out = []
    for seed in seeds:
        amp = surface(c, seed, side)
        z = []
        for i, (p, o) in enumerate(scan):
            clean = (waves_at(list(amp), how, p, o, side) @ np.array(list(amp.values()))).real
            z.append(clean+construct.noise(settings, c, seed, i, len(clean))/1000)
        status, reason, ratio = fit.decide(np.concatenate(z), sd)
        out.append(dict(seed=seed, status=status, reason=reason, ratio=ratio, true=reference(amp, side)))
    return out


def saved(condition):
    with (HERE/'blind'/'rows.csv').open() as stream:
        return {int(r['seed']): r for r in csv.DictReader(stream)
                if r['condition'] == condition and r['rung'] == 'as set'}


def compare(settings, c, seeds):
    """Number of seeds checked, disagreements in status, largest differences in the two area ratios."""
    rows, gap, truth, wrong = saved(c['id']), 0., 0., []
    for r in primary(settings, c, seeds):
        s = rows[r['seed']]
        truth = max(truth, abs(r['true']-float(s['true_ratio'])))
        if (r['status'], r['reason']) != (s['status'], s['reason']):
            wrong.append(r['seed'])
        if r['ratio'] is not None:
            gap = max(gap, abs(r['ratio']-float(s['ratio'])))
    return len(seeds), wrong, gap, truth


if __name__ == '__main__':
    settings = json.loads((HERE/'blind-settings.json').read_text())
    bad = False
    for c in settings['conditions']:
        n, wrong, gap, truth = compare(settings, c, settings['seeds'])
        bad |= bool(wrong) or gap > 1e-9 or truth > 1e-6
        print(f"{c['id']}: {n} surfaces, {len(wrong)} status disagreements, "
              f"largest difference in ratio {gap:.1e}, in reference area {truth:.1e}", flush=True)
    raise SystemExit(bad)

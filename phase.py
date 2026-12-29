"""How the starting point of a scan changes the area it reports. Writes phase/.

Lengths in metres unless labeled. Every ratio is geometric area over footprint.
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from texture import RMS, SIDE, area, integral, metrics, random_map, wave

OUT = Path(__file__).resolve().parent/'phase'
A = RMS*math.sqrt(2)
WAVES = (2, 8)                          # cycles across the footprint, 8 μm and 2 μm
CELLS = (8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40, 48, 64, 96, 128, 192, 256, 512)
ORIGINS = 720
PHASES = 2*np.pi*np.arange(ORIGINS)/ORIGINS
TREATMENTS = ('point samples', 'pixel average', 'blur of half a pitch', 'interpolated afterwards')
SIGMAS = (250e-9, 800e-9)
OLD, NEW = range(24), range(4100, 4124)


def mean_factor(u):
    """Mean of √(1 + u² cos²) over a period, (2/π) E(−u²), by the arithmetic–geometric mean."""
    m = u*u/(1+u*u)
    a, g, c, total, power = 1., math.sqrt(1-m), math.sqrt(m), m/2, .5
    for _ in range(8):                  # converges quadratically
        a, g, c = (a+g)/2, math.sqrt(a*g), (a-g)/2
        power *= 2
        total += power*c*c
    return math.sqrt(1+u*u)*(1-total)/a


def continuum(cycles):
    return mean_factor(2*np.pi*cycles*A/SIDE)


def profiles(n, cycles, treatment='point samples', phases=PHASES):
    """Closed height profiles, one row per origin."""
    x = cycles/n                        # pitch in wavelengths
    gain = {'pixel average': np.sinc(x), 'blur of half a pitch': np.exp(-.5*(np.pi*x)**2)}.get(treatment, 1.)
    z = gain*A*np.sin(2*np.pi*((cycles*np.arange(n)) % n)/n+np.asarray(phases)[:, None])
    if treatment == 'interpolated afterwards':
        z = interpolate(z, 16)
    return np.column_stack([z, z[:, 0]])


def interpolate(z, times):
    """Periodic Fourier interpolation. An even count splits its highest mode between ±."""
    n = z.shape[-1]
    f = np.fft.fftshift(np.fft.fft(z), axes=-1)
    if n % 2 == 0:
        f = np.concatenate([f[..., :1]/2, f[..., 1:], f[..., :1]/2], -1)
    out = np.zeros((*z.shape[:-1], n*times), complex)
    k = np.arange(f.shape[-1])-n//2
    out[..., k % (n*times)] = f
    return np.fft.ifft(out).real*times


def strip(z):
    """Area ratio of a profile extruded across the footprint. Same facets as texture.area."""
    p = SIDE/(z.shape[-1]-1)
    return np.hypot(1, np.diff(z, axis=-1)/p).mean(-1)


def spread(v):
    lo, hi = np.percentile(v, [2.5, 97.5])
    return dict(least=float(v.min()), low=float(lo), mean=float(v.mean()), high=float(hi), most=float(v.max()))


def sweep():
    rows = []
    for cycles in WAVES:
        true = continuum(cycles)
        for treatment in TREATMENTS:
            for n in CELLS:
                z = profiles(n, cycles, treatment)
                rms = z[:, :-1].std(-1)
                rows.append(dict(wavelength_um=16/cycles, treatment=treatment, pitch_nm=SIDE/n*1e9,
                                 samples_per_period=n/cycles, true=true, **spread(strip(z)),
                                 # below a billionth of a nanometre only rounding is left
                                 sampled_rms_least_nm=round(float(rms.min()*1e9), 9),
                                 sampled_rms_most_nm=round(float(rms.max()*1e9), 9)))
    return rows


def inversions():
    """How often the 2 μm wave appears to have less area than the 8 μm wave."""
    out = []
    for n in CELLS:
        long, short = (strip(profiles(n, c)) for c in WAVES)
        out.append(dict(pitch_nm=SIDE/n*1e9, independent_origins=float((short[:, None] < long-1e-12).mean()),
                        same_origin=float(np.mean(strip(profiles(n, 8, phases=4*PHASES)) < long-1e-12))))
    return out


def matched():
    """Rescale every scan of the 2 μm wave to a sampled RMS of 250 nm."""
    out = []
    for n in (8, 16, 24, 32):
        z = profiles(n, 8)
        rms = z[:, :-1].std(-1)
        ok = rms > 1e-6*RMS
        row = dict(pitch_nm=SIDE/n*1e9, origins=len(z), undefined=int((~ok).sum()))
        if ok.any():
            row.update(spread(strip(z[ok]*(RMS/rms[ok])[:, None])))
        out.append(row)
    return out


def tilted_wave(n, a, b, phase=0.):
    """a cycles along x, b along y. Every node is evaluated, so nothing has to close."""
    i = np.arange(n+1)/n
    return A*np.sin(2*np.pi*(b*i[:, None]+a*i)+phase)


def rotation():
    phases = PHASES[::10]
    out = dict(origins=len(phases), true=continuum(10), scans=[])
    for a, b in ((10, 0), (6, 8)):
        for n in (10, 15, 20, 25, 30, 40, 80, 160, 320):
            v = np.array([[area(tilted_wave(n, a, b, q), SIDE/n, d)/SIDE**2 for d in (False, True)] for q in phases])
            out['scans'].append(dict(cycles=[a, b], pitch_nm=SIDE/n*1e9, **spread(v[:, 0]),
                                     diagonal_gap=float(abs(v[:, 0]-v[:, 1]).max())))
    # 8 cycles at 30° do not close on the square. Tensor Gauss–Legendre over the same window.
    a, b = 8*math.cos(math.pi/6), 8*math.sin(math.pi/6)
    g, w = np.polynomial.legendre.leggauss(200)
    t = 2*np.pi*(b*(g[:, None]+1)/2+a*(g+1)/2)
    true = float(np.sum(w[:, None]*w*np.hypot(1, 2*np.pi*8*A/SIDE*np.cos(t)))/4)
    z = tilted_wave(512, a, b)
    wrapped = np.pad(z[:-1, :-1], ((0, 1), (0, 1)), mode='wrap')
    out['open_30_degrees'] = dict(true=true, pitch_nm=SIDE/512*1e9, evaluated_edge=area(z, SIDE/512)/SIDE**2,
                                  wrongly_wrapped=area(wrapped, SIDE/512)/SIDE**2)
    return out


class Field:
    """One random surface as a fixed Fourier sum taken from the published 128 × 128 map."""

    def __init__(self, seed, sigma):
        f = np.fft.fftshift(np.fft.fft2(random_map(seed, sigma)[:-1, :-1]))/128**2
        self.f = f[1:, 1:]              # modes −63…63, the unpaired highest mode is dropped
        self.m = np.arange(-63, 64)

    def on(self, n, shift=(0, 0), factor=None):
        """Heights at n × n nodes starting at shift (y, x) in footprints, n ≥ 128 or a divisor of 128."""
        size = max(n, 128)
        f = self.f*np.exp(2j*np.pi*(self.m[:, None]*shift[0]+self.m*shift[1]))
        if factor is not None:
            f = f*factor
        full = np.zeros((size, size), complex)
        full[np.ix_(self.m % size, self.m % size)] = f
        return np.fft.ifft2(full).real[::size//n, ::size//n]*size**2

    def closed(self, n, shift=(0, 0)):
        return np.pad(self.on(n, shift), ((0, 1), (0, 1)), mode='wrap')

    def true(self, n=512):
        k = 2j*np.pi*self.m/SIDE
        return float(np.sqrt(1+self.on(n, factor=k)**2+self.on(n, factor=k[:, None])**2).mean())


def random_surfaces():
    convergence, origins = [], []
    for sigma in SIGMAS:
        for label, seeds in (('published', OLD), ('new', NEW)):
            fields = [Field(s, sigma) for s in seeds]
            true = np.array([f.true() for f in fields])
            last = None
            for n in (32, 64, 128, 256, 512, 1024):
                v = np.array([[area(z, SIDE/n, d)/SIDE**2 for d in (False, True)] for z in (f.closed(n) for f in fields)])
                error = v[:, 0]-true
                convergence.append(dict(filter_nm=sigma*1e9, seeds=label, pitch_nm=SIDE/n*1e9, true_mean=float(true.mean()),
                                        ratio_mean=float(v[:, 0].mean()), worst_error=float(abs(error).max()),
                                        error_fell_by=[float(q) for q in ((last/error).min(), (last/error).max())] if last is not None else None,
                                        diagonal_gap=float(abs(v[:, 0]-v[:, 1]).max())))
                last = error
            if label == 'new':
                for n in (16, 32, 64, 128):
                    v = np.array([[area(f.closed(n, (i/8/n, j/8/n)), SIDE/n)/SIDE**2 for i in range(8) for j in range(8)] for f in fields])
                    origins.append(dict(filter_nm=sigma*1e9, pitch_nm=SIDE/n*1e9, maps=len(v), origins=v.shape[1],
                                        true_mean=float(true.mean()), ratio_mean=float(v.mean()),
                                        sd_over_origins=float(np.sqrt(v.var(1, ddof=1).mean())),
                                        sd_between_maps=float(v.mean(1).std(ddof=1)),
                                        sd_new_map_one_start=float(v[:, 0].std(ddof=1)),
                                        widest_range_in_one_map=float(np.ptp(v, axis=1).max())))
    return dict(convergence=convergence, origins=origins)


def shapes():
    """Unit-RMS profiles of one period as functions of t in periods."""
    corners, levels = [0, .1, .5, .6, 1], [-1, 1, 1, -1, -1]
    # each of the two edges is a tenth of the period, with mean square 1/3
    level = 1/math.sqrt(.8+.2/3)
    return {'sine': lambda t: math.sqrt(2)*np.sin(2*np.pi*t),
            'triangle': lambda t: math.sqrt(3)*(1-4*abs(t % 1-.5)),
            'groove': lambda t: level*np.interp(t % 1, corners, levels)}


def beyond():
    """Added after an independent check. Other profiles, other directions and a period that does not close."""
    x0 = np.arange(ORIGINS)[:, None]/ORIGINS
    out = dict(note='Added after an independent check.', shape=[], direction=[], interpolation=[])
    for name, f in shapes().items():
        fine = RMS*f(np.arange(20001)/20000)
        true = float(np.hypot(1, np.diff(fine)/1e-10).mean())
        for n in (16, 32, 64, 128):
            r = np.hypot(1, np.diff(RMS*f(x0+np.arange(n+1)*8/n), axis=1)/(SIDE/n)).mean(1)
            out['shape'].append(dict(shape=name, wavelength_um=2, pitch_nm=SIDE/n*1e9, true=true, **spread(r)))
    # 1.6 μm wave. Open window, every node evaluated.
    for degrees, pitch in [(d, 800e-9) for d in (0, 1, 2, 5, 10, 30, 53.13)]+[(45, 1.6e-6/math.sqrt(2))]:
        n = round(SIDE/pitch)
        i, q = np.arange(n+1)*pitch/1.6e-6, math.radians(degrees)
        v = np.array([[area(A*np.sin(2*np.pi*(i[:, None]*math.sin(q)+i*math.cos(q))+s), pitch, d)/(n*pitch)**2
                       for d in (False, True)] for s in PHASES[::10]])
        out['direction'].append(dict(degrees=degrees, pitch_nm=pitch*1e9, true=continuum(10), **spread(v[:, 0]),
                                     diagonal_gap=float(abs(v[:, 0]-v[:, 1]).max())))
    for wavelength in (2., 2.1):
        for n in (64, 512):
            z = A*np.sin(2*np.pi*(x0[::10]+np.arange(n+1)*16/n/wavelength))
            smooth = interpolate(z[:, :-1], 16)
            true = mean_factor(2*np.pi*A/(wavelength*1e-6))
            out['interpolation'].append(dict(
                wavelength_um=wavelength, pitch_nm=SIDE/n*1e9, true=true,
                lines_worst_error=float(abs(strip(z)-true).max()),
                fourier_worst_error=float(abs(strip(np.column_stack([smooth, smooth[:, 0]]))-true).max())))
    return out


def limits():
    """Added after the sweep. A wavelength that does not fit the grid, and noisy heights."""
    x0 = np.arange(ORIGINS)/ORIGINS
    out = dict(note='Chosen after the main sweep. Exploratory.', wavelength_off=[], height_noise=[])
    for wavelength, cells in ((2.0, 16), (2.02, 16), (2.1, 16), (2.1, 4), (2.02, 160)):
        # Open window at 1 μm pitch. The end sample is evaluated, nothing is wrapped
        z = A*np.sin(2*np.pi*(x0[:, None]+np.arange(cells+1)/wavelength))
        r = np.hypot(1, np.diff(z, axis=1)/1e-6).mean(1)
        out['wavelength_off'].append(dict(wavelength_um=wavelength, window_um=cells, pitch_nm=1000,
                                          true=mean_factor(2*np.pi*A/(wavelength*1e-6)), **spread(r)))
    for n in (16, 64, 128, 256, 512):
        v = [metrics(wave(n, 8, phase=np.pi/2)+np.random.default_rng(s).normal(0, 5e-9, (n+1, n+1)))['ratio'] for s in range(4200, 4208)]
        out['height_noise'].append(dict(noise_rms_nm=5, pitch_nm=SIDE/n*1e9, repeats=len(v), clean=metrics(wave(n, 8, phase=np.pi/2))['ratio'],
                                        mean=float(np.mean(v)), sd=float(np.std(v, ddof=1))))
    return out


def references(rows):
    x, w = np.polynomial.legendre.leggauss(200)
    gauss = lambda u: float(np.sum(w*np.hypot(1, u*np.cos(np.pi*(x+1)/4)))/2)
    slope = lambda c: 2*np.pi*c*A/SIDE
    point = [r for r in rows if r['treatment'] == 'point samples']
    means = [r['mean']-mean_factor(2*A*math.sin(math.pi/r['samples_per_period'])/(r['pitch_nm']*1e-9)) for r in point]
    two = strip(profiles(16, 8))-np.hypot(1, 2*A*np.sin(PHASES)/(SIDE/16))
    mesh = [metrics(wave(n, c, phase=q))['ratio']-strip(profiles(n, c, phases=[q]))[0]
            for n in (8, 14, 16, 64) for c in WAVES for q in (0., .3, 2.)]
    j, i = np.indices((17, 17))
    planes = [area(s*i+t*j+h, 1.)/256-math.sqrt(1+s*s+t*t) for s, t in ((0, 0), (.3, -.7)) for h in (0, .37, 5)]
    fine = [max(abs(r['least']-r['true']), abs(r['most']-r['true'])) for r in point if r['pitch_nm'] == 31.25]
    worst = lambda v: float(np.max(np.abs(v)))
    return dict(tolerance=1e-12,
                elliptic_minus_gauss_legendre=worst([continuum(c)-gauss(slope(c)) for c in WAVES]),
                elliptic_minus_published_sum=worst([continuum(c)-integral(c) for c in WAVES]),
                phase_means_minus_elliptic=worst(means), two_per_period_minus_formula=worst(two),
                one_per_period_minus_one=worst(strip(profiles(8, 8))-1),
                strip_minus_mesh=worst(mesh), planes=worst(planes),
                linear_interpolation_changes_area=worst(strip(linear(profiles(14, 8), 16))-strip(profiles(14, 8))),
                finest_pitch_error=dict(value=worst(fine), tolerance=3e-4))


def linear(z, times):
    n = z.shape[-1]-1
    x = np.arange(n*times+1)/times
    return np.array([np.interp(x, np.arange(n+1), row) for row in z])


def settled(rows):
    """First pitch from which the range over origins stays below 1% of the true excess area."""
    out = {}
    for cycles in WAVES:
        r = [q for q in rows if q['treatment'] == 'point samples' and q['wavelength_um'] == 16/cycles]
        bad = [i for i, q in enumerate(r) if q['most']-q['least'] >= .01*(q['true']-1)]
        out[f'{16//cycles} um'] = dict(pitch_nm=r[max(bad, default=-1)+1]['pitch_nm'], samples_per_period=r[max(bad, default=-1)+1]['samples_per_period'])
    return out


def main():
    from phase_page import build
    OUT.mkdir(exist_ok=True)
    rows = sweep()
    with (OUT/'sweep.csv').open('w', newline='') as stream:
        w = csv.DictWriter(stream, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    checks = dict(zip(('0', '45', '90'), strip(profiles(16, 8, phases=np.pi/4*np.arange(3))).tolist()))
    result = dict(source='simulated', footprint_um2=256, physical_rms_nm=250,
                  origins='720 equally spaced over one period, all equally likely',
                  true_ratio={f'{16//c} um': continuum(c) for c in WAVES},
                  ratio_at_1000_nm_by_phase_degrees=checks, inversion=inversions(), origin_stops_mattering=settled(rows),
                  matched_sampled_rms=matched(), rotation=rotation(), random=random_surfaces(), limits=limits(), beyond=beyond(), checks=references(rows))
    (OUT/'results.json').write_text(json.dumps(result, indent=1, allow_nan=False)+'\n')
    build(rows, result)
    return result


if __name__ == '__main__':
    r = main()
    print(json.dumps({k: r[k] for k in ('true_ratio', 'ratio_at_1000_nm_by_phase_degrees', 'origin_stops_mattering', 'checks')}, indent=1))

"""Periodic synthetic profilometry. Lengths in metres unless labeled."""
from pathlib import Path
import hashlib
import json
import numpy as np

SIDE, RMS = 16e-6, 250e-9
UNITS = dict(footprint_m2='m2', rms_height_m='m', pitch_m='m', geometric_area_ratio='1')


def area(z, pitch, reverse=False):
    """Sum facets from a height array including both boundary rows and columns."""
    z = np.asarray(z, dtype=float)
    if z.ndim != 2 or min(z.shape) < 2 or not np.isfinite(z).all():
        raise ValueError('Need finite heights covering at least one cell')
    if not np.isfinite(pitch) or pitch <= 0:
        raise ValueError('Pitch must be positive')
    if reverse:
        z = z[:, ::-1]
    dx = np.diff(z, axis=1)
    dy = np.diff(z, axis=0)

    def facets(x, y):
        # (pitch,0,x) cross (0,pitch,y) = pitch * (-x,-y,pitch)
        return pitch * np.sqrt(x*x+y*y+pitch*pitch).sum()/2

    return facets(dx[:-1], dy[:, :-1]) + facets(dx[1:], dy[:, 1:])


def wave(n, cycles, blur=0., phase=0.):
    """Point samples including the repeated end. phase in radians is the wave's phase at the first one."""
    if n < 1 or cycles < 1 or blur < 0 or not np.isfinite(phase):
        raise ValueError('Invalid scan')
    k = 2*np.pi*cycles/SIDE
    amplitude = RMS*np.sqrt(2)*np.exp(-.5*(k*blur)**2)
    profile = amplitude*np.sin(2*np.pi*((cycles*np.arange(n)) % n)/n + phase)
    return np.broadcast_to(np.append(profile, profile[0]), (n+1, n+1))


def integral(cycles):
    # Periodic trapezoidal rule in phase, independent of the mesh.
    phi = np.arange(65536)*(2*np.pi/65536)
    return np.hypot(1, np.sqrt(2)*RMS*2*np.pi*cycles/SIDE*np.cos(phi)).mean()


def random_map(seed, sigma, n=128):
    noise = np.random.default_rng(seed).standard_normal((n,n))
    k2 = (2*np.pi*np.fft.fftfreq(n, SIDE/n))**2
    z = np.fft.ifft2(np.fft.fft2(noise)*np.exp(-.5*sigma**2*(k2[:,None]+k2))).real
    z = (z-z.mean())*RMS/z.std()
    return np.pad(z, ((0,1),(0,1)), mode='wrap')


def metrics(z):
    p = SIDE/(len(z)-1)
    u = z[:-1,:-1]
    dx = np.diff(z, axis=1)[:-1, :]
    dy = np.diff(z, axis=0)[:, :-1]
    return dict(pitch_nm=p*1e9, rms_nm=u.std()*1e9,
                slope_rms=np.sqrt(np.mean(dx**2+dy**2))/p,
                ratio=area(z,p)/SIDE**2, opposite=area(z,p,True)/SIDE**2)


def ensemble(sigma):
    rows = []
    for seed in range(24):
        z = random_map(seed, sigma)
        u = z[:-1,:-1]
        ac = np.fft.ifft2(abs(np.fft.fft2(u))**2).real
        c = (ac[:,0]+ac[0])/(2*ac[0,0])
        j = np.flatnonzero(c <= 1/np.e)[0]
        lag = j-1 + (c[j-1]-1/np.e)/(c[j-1]-c[j])
        rows.append(dict(seed=seed, length_um=lag*SIDE/len(u)*1e6, **metrics(z)))
    return rows


def save(file, obj):
    file.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n', encoding='utf8')
    return hashlib.sha256(file.read_bytes()).hexdigest()


def export(root):
    root.mkdir(exist_ok=True)
    data = dict(footprint_m2=SIDE**2, rms_height_m=RMS, pitch_m=SIDE/512,
                geometric_area_ratio=metrics(wave(512, 8))['ratio'])
    digest = save(root/'surface.json', data)
    save(root/'manifest.json', dict(schema_version=1, project='P082', revision='development',
         scenario_id='sine8', input_class='simulated', provenance='texture.wave(512,8)',
         seed=None, units=UNITS, parameters=dict(wavelength_m=SIDE/8),
         filter='point samples, no prefilter', sha256={'surface.json':digest}))


def read(root):
    raw = (root/'surface.json').read_bytes()
    m = json.loads((root/'manifest.json').read_bytes())
    if (m.get('schema_version') != 1 or m.get('units') != UNITS or
            m.get('input_class') != 'simulated' or m.get('scenario_id') != 'sine8' or
            m.get('sha256') != {'surface.json': hashlib.sha256(raw).hexdigest()}):
        raise ValueError('Unsupported or damaged sine8 bundle')
    d = json.loads(raw)
    if (d.keys() != UNITS.keys() or any(type(x) not in (int,float) or
            not np.isfinite(x) or x <= 0 for x in d.values()) or d['geometric_area_ratio'] < 1):
        raise ValueError('Invalid geometry')
    return d


def study():
    waves = []
    for cycles in (2,8):
        scans = []
        for n in (8,16,32,64,128,256,512):
            z = wave(n, cycles)
            scans.append(dict(**metrics(z), profile_nm=np.round(z[0]*1e9, 4).tolist(),
                              blur_ratio=metrics(wave(n,cycles,160e-9))['ratio']))
        waves.append(dict(lambda_um=16/cycles, exact=integral(cycles), scans=scans))
    out = dict(source='simulated', side_um=16, rms_nm=250, blur_sigma_nm=160,
               waves=waves, random_by_sigma_nm={str(s):ensemble(s*1e-9) for s in (250,800)})
    save(Path('results.json'),out)
    export(Path('bundle'))
    print(read(Path('bundle')))
    for w in waves:
        print(w['lambda_um'], w['exact'], w['scans'][-1]['ratio'], w['scans'][0]['ratio'])
    for s, rows in out['random_by_sigma_nm'].items():
        for key in ('ratio','length_um','slope_rms'):
            series = [r[key] for r in rows]
            print(s,key,np.mean(series),np.std(series,ddof=1)/np.sqrt(len(rows)))
        print('max diagonal gap',max(abs(r['ratio']-r['opposite']) for r in rows))


if __name__ == '__main__':
    study()

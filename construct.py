"""The surfaces and noise of blind-settings.json, transcribed from its formulas. No decision rule."""
import math
import numpy as np
import alias as a

NOISE_STREAM = 8290000


def weight(c, m):
    text, p = c['weight_formula'], c['parameters']
    if text == 'W(m)=1.':
        return np.ones_like(m)
    if text == 'W(m)=m^(-beta).':
        return m**-p['beta']
    if text == 'W(m)=exp(-((m-m0)^2)/(2*width^2)).':
        return np.exp(-(m-p['m0'])**2/(2*p['width']**2))
    raise ValueError(f'unknown weight {text}')


def terms(settings, c, seed):
    waves = a.modes(c['surface_modes_K']).astype(float)
    n = len(waves)
    draw = np.random.default_rng(seed).standard_normal(2*n)
    w = weight(c, np.hypot(*waves.T))
    draw = draw*np.r_[w, w]
    draw *= c['rms_nm']/1000/math.sqrt((draw**2).sum()/2)
    cos, sin = draw[:n], draw[n:]
    extra = c['added_component']
    if extra:
        if not extra['formula'].startswith('h += sqrt(2)*ripple_rms*sin(2*pi*(kx*x+ky*y)/16 + theta)'):
            raise ValueError('unknown added component')
        theta = np.random.default_rng([seed, 1]).uniform(0, 2*math.pi)
        height = math.sqrt(2)*extra['ripple_rms_nm']/1000
        waves = np.vstack([waves, (extra['kx'], extra['ky'])])
        cos = np.r_[cos, height*math.sin(theta)]
        sin = np.r_[sin, height*math.cos(theta)]
    return waves, cos, sin


def noise(settings, c, seed, scan_index, size):
    """Nanometres at each node in alias.nodes order, one stream per seed, condition and scan."""
    index = [q['id'] for q in settings['conditions']].index(c['id'])
    rng = np.random.default_rng([NOISE_STREAM, seed, index, scan_index])
    sd = c['noise_sd_nm']
    if c['noise_formula'] == 'Independent N(0,noise_sd^2) per sample.':
        return sd*rng.standard_normal(size)
    if c['noise_formula'].startswith('Per scan, sample (row r, column q)'):
        side = math.isqrt(size)
        f = c['parameters']['f']
        e = rng.standard_normal((side, side))
        g = rng.standard_normal(side)
        return (math.sqrt(1-f)*sd*e+math.sqrt(f)*sd*g[:, None]).ravel()
    raise ValueError('unknown noise formula')

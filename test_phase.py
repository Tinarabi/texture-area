import csv
import json
import math
import shutil
import subprocess
import unittest
import numpy as np
import phase as p
from texture import RMS, SIDE, area, integral, metrics, wave


def stored():
    return json.loads((p.OUT/'results.json').read_text())


class Reference(unittest.TestCase):
    def test_elliptic_integral(self):
        self.assertEqual(p.mean_factor(0.), 1.)
        # E(1/2) from the lemniscate, Γ(1/4)²/(8√π) + π^{3/2}/Γ(1/4)². u = 1 gives √2 · 2/π · E(1/2)
        g = math.gamma(.25)**2
        e = g/(8*math.sqrt(math.pi))+math.pi**1.5/g
        self.assertAlmostEqual(p.mean_factor(1.), math.sqrt(2)*2/math.pi*e, places=14)
        for c in p.WAVES:
            self.assertAlmostEqual(p.continuum(c), integral(c), places=12)

    def test_random_gradient(self):
        # A single mode must return the elliptic integral
        f = p.Field(0, 800e-9)
        f.f = np.zeros_like(f.f)
        f.f[63, 63+8], f.f[63, 63-8] = p.A/2j, -p.A/2j
        self.assertAlmostEqual(f.true(), p.continuum(8), places=12)
        np.testing.assert_allclose(f.closed(64), wave(64, 8), atol=1e-20)
        np.testing.assert_allclose(f.closed(64, (0, .01)), wave(64, 8, phase=2*np.pi*.08), atol=1e-20)


class Origin(unittest.TestCase):
    def test_default_is_unchanged(self):
        for n in (8, 14, 512):
            np.testing.assert_array_equal(wave(n, 8), wave(n, 8, 0., 0.))
        saved = json.loads((p.OUT.parent/'bundle/surface.json').read_text())['geometric_area_ratio']
        self.assertAlmostEqual(metrics(wave(512, 8))['ratio'], saved, delta=1e-14)

    def test_ends_meet(self):
        z = wave(14, 8, phase=.7)
        np.testing.assert_array_equal(z[:, 0], z[:, -1])
        np.testing.assert_array_equal(z[0], z[-1])

    def test_one_and_two_samples_per_period(self):
        for q in (0, .4, math.pi/4, math.pi/2, 3.):
            self.assertAlmostEqual(metrics(wave(8, 8, phase=q))['ratio'], 1, places=12)
            slope = 2*p.A*math.sin(q)/(SIDE/16)
            self.assertAlmostEqual(metrics(wave(16, 8, phase=q))['ratio'], math.hypot(1, slope), places=12)

    def test_whole_pitch_changes_nothing(self):
        # Starting one sample later on a closed profile only renames the samples
        for n in (14, 16, 40):
            a, b = p.strip(p.profiles(n, 8, phases=[.3, .3+2*math.pi*8/n]))
            self.assertAlmostEqual(a, b, places=14)

    def test_plane_control(self):
        j, i = np.indices((9, 9))
        for h in (0, .3):
            self.assertAlmostEqual(area(2*(i+h)+3*j, 1.)/64, math.sqrt(14), places=12)

    def test_negative_phase_and_blur(self):
        x = np.arange(21)/20
        np.testing.assert_allclose(wave(20, 8, phase=-.7)[0], p.A*np.sin(16*np.pi*x-.7), atol=1e-20)
        k = 16*np.pi/SIDE
        np.testing.assert_allclose(wave(20, 8, blur=1e-7), wave(20, 8)*math.exp(-(k*1e-7)**2/2), atol=1e-20)

    def test_bad_phase(self):
        for q in (np.nan, np.inf):
            with self.assertRaises(ValueError):
                wave(8, 2, phase=q)


class Treatment(unittest.TestCase):
    def test_interpolation(self):
        q = [.2, 1.3]
        for n, good in ((16, False), (12, False), (18, True), (40, True)):
            v = p.strip(p.profiles(n, 8, 'interpolated afterwards', q))
            self.assertEqual(bool(np.all(abs(v-p.continuum(8)) < 1e-3)), good)

    def test_highest_mode_keeps_its_size(self):
        z = np.cos(np.pi*np.arange(16))[None]
        np.testing.assert_allclose(p.interpolate(z, 8)[0], np.cos(np.pi*np.arange(128)/8), atol=1e-12)

    def test_blur_is_half_a_pitch(self):
        # Gaussian average with SD of half a pitch, summed directly
        n, u = 20, np.linspace(-6, 6, 4001)
        w = np.exp(-u*u/2)
        got = p.profiles(n, 8, 'blur of half a pitch', [.3])[0, :-1]
        want = [(w*p.A*np.sin(16*np.pi*(j+u/2)/n+.3)).sum()/w.sum() for j in range(n)]
        np.testing.assert_allclose(got, want, atol=1e-14)

    def test_interpolation_keeps_samples(self):
        z = p.profiles(14, 8)[:3, :-1]
        np.testing.assert_allclose(p.interpolate(z, 16)[:, ::16], z, atol=1e-20)

    def test_sampled_rms(self):
        z = p.profiles(16, 8, phases=[math.pi/2])[0, :-1]
        self.assertAlmostEqual(z.std()/RMS, math.sqrt(2), places=12)
        self.assertEqual(p.matched()[0]['undefined'], p.ORIGINS)
        self.assertNotIn('mean', p.matched()[0])

    def test_pixel_average(self):
        # Direct average of a finely sampled wave over each pitch
        n, m = 20, 4000
        x = (np.arange(n*m)+.5)/m-.5
        fine = p.A*np.sin(2*np.pi*8*x/n+.3)
        np.testing.assert_allclose(p.profiles(n, 8, 'pixel average', [.3])[0, :-1], fine.reshape(n, m).mean(1), atol=1e-13)


class Saved(unittest.TestCase):
    def test_references_hold(self):
        c = stored()['checks']
        for k, v in c.items():
            if k not in ('tolerance', 'finest_pitch_error'):
                self.assertLess(v, c['tolerance'], k)
        self.assertLess(c['finest_pitch_error']['value'], c['finest_pitch_error']['tolerance'])

    def test_second_order_on_fixed_maps(self):
        for r in stored()['random']['convergence']:
            if r['pitch_nm'] <= r['filter_nm']/4:
                self.assertTrue(all(3.5 < q < 4.5 for q in r['error_fell_by']), r)

    def test_sweep_file(self):
        with (p.OUT/'sweep.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), len(p.WAVES)*len(p.TREATMENTS)*len(p.CELLS))
        for a, b in zip(rows, p.sweep()):
            self.assertAlmostEqual(float(a['mean']), b['mean'], places=13)
            self.assertAlmostEqual(float(a['most']), b['most'], places=13)

    def test_inversion_against_closed_form(self):
        r = stored()
        at = {q['pitch_nm']: q['independent_origins'] for q in r['inversion']}
        slope = 4*math.pi*p.A/SIDE*math.sin(math.pi/8)/(math.pi/8)
        long = p.mean_factor(slope)
        want = 2/math.pi*math.asin(math.sqrt(long**2-1)/(2*p.A/1e-6))
        self.assertAlmostEqual(at[1000], want, delta=.002)
        self.assertEqual((at[2000], at[31.25]), (1, 0))

    def test_rescaled_scans(self):
        r = next(q for q in stored()['matched_sampled_rms'] if q['pitch_nm'] == 1000)
        self.assertAlmostEqual(r['least'], math.sqrt(1.25), places=9)
        self.assertAlmostEqual(r['most'], math.sqrt(1.25), places=9)
        self.assertEqual(r['undefined'], 2)

    def test_rotated_scan(self):
        r = next(q for q in stored()['rotation']['scans'] if q['cycles'] == [6, 8] and q['pitch_nm'] == 800)
        y, x = np.indices((21, 21))/20
        v = [area(p.A*np.sin(2*np.pi*(6*x+8*y)+s), .8e-6)/SIDE**2 for s in p.PHASES[::10]]
        self.assertAlmostEqual(r['mean'], np.mean(v), places=12)
        self.assertLess(r['most']-r['least'], 1e-5)
        by = {round(q['degrees']): q for q in stored()['beyond']['direction']}
        self.assertGreater(by[2]['most']-by[2]['least'], .1)
        self.assertAlmostEqual(by[45]['most'], math.hypot(1, 2*p.A/8e-7), places=12)

    def test_noise(self):
        r = next(q for q in stored()['limits']['height_noise'] if q['pitch_nm'] == 31.25)
        rng = np.random.default_rng(77)
        a, b, c = 5*rng.normal(size=(3, 400000))
        slope = 2*math.pi*p.A/2e-6*np.cos(2*np.pi*rng.random(400000))
        want = np.sqrt(1+(slope+(b-a)/31.25)**2+((c-a)/31.25)**2).mean()
        self.assertAlmostEqual(r['mean'], want, delta=.0015)

    def test_period_that_does_not_close(self):
        q = next(q for q in stored()['limits']['wavelength_off'] if (q['wavelength_um'], q['window_um']) == (2.1, 16))
        z = 250*math.sqrt(2)*np.sin(2*np.pi*(np.arange(720)[:, None]/720+np.arange(17)/2.1))
        r = np.sqrt(1+(np.diff(z)/1000)**2).mean(1)
        self.assertAlmostEqual(q['most']-q['least'], np.ptp(r), places=12)
        self.assertLess(np.ptp(r), .07)

    def test_other_shapes(self):
        by = {(q['shape'], q['pitch_nm']): q for q in stored()['beyond']['shape']}
        # A triangle of 250 nm RMS has slope 4 · 250√3 nm / 2 μm everywhere.
        self.assertAlmostEqual(by['triangle', 1000]['true'], math.hypot(1, math.sqrt(3)/2), places=7)
        for f in p.shapes().values():
            self.assertAlmostEqual(np.mean(f((np.arange(100000)+.5)/100000)**2), 1, places=6)
        self.assertGreater(by['triangle', 250]['most']-by['triangle', 250]['least'], .08)
        self.assertLess(by['sine', 250]['most']-by['sine', 250]['least'], .001)

    def test_random_origins(self):
        r = next(q for q in stored()['random']['origins'] if (q['filter_nm'], q['pitch_nm']) == (250, 1000))
        v = []
        for seed in p.NEW:
            # Move along both axes on a mesh eight times finer
            z = p.Field(seed, 250e-9).on(128)
            v.append([area(np.pad(np.roll(z, (-i, -j), (0, 1))[::8, ::8], (0, 1), mode='wrap'), 1e-6)/SIDE**2
                      for i in range(8) for j in range(8)])
        v = np.array(v)
        self.assertAlmostEqual(r['sd_over_origins'], math.sqrt(v.var(1, ddof=1).mean()), places=10)
        self.assertAlmostEqual(r['sd_between_maps'], v.mean(1).std(ddof=1), places=10)

    def test_page_data(self):
        text = (p.OUT/'index.html').read_text()
        data = json.loads(text.split('const D=', 1)[1].split(',$=', 1)[0])
        np.testing.assert_allclose(data['true'], [integral(c) for c in p.WAVES], rtol=1e-12)
        with (p.OUT/'sweep.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        for i, c in enumerate(p.WAVES):
            for j, t in enumerate(p.TREATMENTS):
                want = [[float(r[k]) for k in ('least', 'mean', 'most')] for r in rows
                        if float(r['wavelength_um']) == 16/c and r['treatment'] == t]
                np.testing.assert_allclose(data['rows'][i][j], want, rtol=1e-13)

    @unittest.skipUnless(shutil.which('node'), 'needs Node to run the page formulas')
    def test_page_formulas(self):
        text = (p.OUT/'index.html').read_text()
        code = 'const '+text[text.index('SIDE=16000'):text.index('const f=(v,d)')].replace("COL=['var(--a)','var(--b)'],", '')
        code += 'console.log(JSON.stringify([0,1].map(w=>[14,16,40].map(n=>[0,1,2,3].map(h=>[ratio(scan(w,n,.3,h)),scan(w,n,.3,h)[1]])))))'
        got = json.loads(subprocess.run(['node', '-e', code], capture_output=True, text=True, check=True).stdout)
        for w, c in enumerate(p.WAVES):
            for i, n in enumerate((14, 16, 40)):
                for h, t in enumerate(p.TREATMENTS):
                    z = p.profiles(n, c, t, [.3])
                    np.testing.assert_allclose(got[w][i][h], [p.strip(z)[0], z[0, 1]*1e9], rtol=1e-9)

    def test_page_is_current(self):
        head, tail = (p.OUT.parent/'phase.in').read_text().split('/*DATA*/null')
        page = (p.OUT/'index.html').read_text()
        self.assertTrue(page.startswith(head) and page.endswith(tail))

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import unittest
from pathlib import Path
import numpy as np
import alias as a
import alias_page as page
from texture import area, read

HERE = Path(__file__).resolve().parent
SINGLE, HALF, SHIFTED = a.SCANS.values()
# files of the earlier studies as they were before this one
KEPT = {
    'results.json': 'aec3a8087a5c36fed78e6cf7e06987b860e42fbd3e6b00982d2182cfd04ea811',
    'bundle/manifest.json': '1c0453e8ba2cdd5984b0816c7c8fd4d1007619b87a1142b2e8caf4471750364d',
    'bundle/surface.json': '148f4b34b0a01b1e30f9d81738bc1219a9e801ff8e092ea5c18a10254da6550a',
    'index.html': '2bddc36aa55083ad8b00804bc37f1544546f54c5d3ee5729ae3769e744be161d',
    'comparison.svg': 'b0b9235d04639f8fb30e18f8cae5701c92903c6c64f73bde4b9940793c506639',
    'phase/results.json': 'fef028bbc0c4dd548a3583a3e1fe0790e4f55223f834ceb221e51c5409a43a88',
    'phase/sweep.csv': 'a7299f432e20ac86084bbc31949967d41a34244af37fa50d5c1e1a5ce9d3a3bc',
    'phase/starts.svg': 'f56489d3f930b130b04b422216597d916e5a1c8f936fa5a6e77a73fd01888c9f',
    'phase/index.html': 'f246cb544811548452842b08b2dee74acf682452c238dae0a47dae988875502c',
    'texture.py': '0d3641ee199337b38f523bf65aca05966d39474be96c409fecf9741c12ecc003',
    'phase.py': '9d4969cf15921ab4ed63393fef9e083e5cde12e1054c42200f59ad89fec4d9f3',
}


def stored():
    return json.loads((a.OUT/'results.json').read_text())


def rule_area(f, amplitude=a.A, order=400):
    """Gauss-Legendre over a quarter period, sharing nothing with the two references of alias.py."""
    x, w = np.polynomial.legendre.leggauss(order)
    return float(np.sum(w*np.hypot(1, 2*np.pi*f*amplitude*np.cos(np.pi*(x+1)/4)))/2)


class Settings(unittest.TestCase):
    def test_fixed_settings(self):
        self.assertEqual((a.SIDE, a.RMS, a.PAIR, a.PHASE, a.PITCH, a.BLUR), (16., .25, (.125, 1.125), .7, 1., .16))
        self.assertEqual((a.MODES, a.NOISE, a.SURFACES), ((4, 7, 9, 14), (0., 1., 5., 20., 80.), 48))
        self.assertEqual((a.RANK, a.RESIDUAL_FACTOR, a.RESIDUAL_FLOOR, a.NOISE_SHARE, a.BUDGET), (1e-6, 1.5, 1., .01, .02))
        self.assertEqual((a.SEEDS, a.NOISE_SEED), (8210000, 8230000))
        self.assertEqual(SINGLE, ((1., 0.),))
        self.assertEqual(HALF, ((1., 0.), (.5, 0.)))
        self.assertEqual(SHIFTED, ((1., 0.), (1., .25)))


class Pair(unittest.TestCase):
    def test_identical_samples(self):
        n = np.arange(17)
        z = [250*math.sqrt(2)*np.sin(2*np.pi*f*n+.7) for f in (.125, 1.125)]
        self.assertLess(np.abs(z[0]-z[1]).max()/1000, 1e-12)
        self.assertLess(a.difference((.125, .7), (1.125, .7), SINGLE), 1e-12)
        self.assertGreater(a.difference((.125, .7), (1.125, .7), HALF), .6)
        self.assertGreater(a.difference((.125, .7), (1.125, .7), SHIFTED), .4)

    def test_areas(self):
        for f, want in zip(a.PAIR, (1.01901, 1.94414)):
            self.assertAlmostEqual(rule_area(f), want, places=5)
            self.assertAlmostEqual(a.quadrature(f), rule_area(f), places=6)
            self.assertAlmostEqual(a.continuum(f), rule_area(f), places=10)
        p = stored()['pair']
        np.testing.assert_allclose(p['ratio_quadrature'], [rule_area(f) for f in a.PAIR], rtol=0, atol=1e-6)
        np.testing.assert_allclose(p['ratio_mesh'][-1]['ratios'], p['ratio_elliptic'], atol=1e-4)

    def test_partners_survive_more_scans(self):
        for scan, f in ((SINGLE, .875), (HALF, 1.875), (SHIFTED, 3.875)):
            self.assertLess(a.difference((.125, .7), (f, math.pi-.7), scan), 1e-12)
        self.assertGreater(a.difference((.125, .7), (.875, math.pi-.7), HALF), .1)

    def test_kernels(self):
        # pixel: direct average over one pitch. blur: direct Gaussian average
        for f in a.PAIR:
            u = (np.arange(20000)+.5)/20000-.5
            self.assertAlmostEqual(float(a.gain(f, 'pixel')), np.cos(2*np.pi*f*u).mean(), places=8)
            v = np.linspace(-8, 8, 4001)
            w = np.exp(-v*v/2)
            self.assertAlmostEqual(float(a.gain(f, 'blur')), (w*np.cos(2*np.pi*f*.16*v)).sum()/w.sum(), places=10)
        with self.assertRaises(ValueError):
            a.gain(1, 'tip')
        for q in stored()['pair']['acquisition']:
            self.assertLess(q['copy_difference_um'], 1e-12)
        pixel = stored()['pair']['acquisition'][1]
        self.assertAlmostEqual(pixel['rms_needed_to_copy_um'], .25*9, places=10)    # sinc(1/8) = 9 sinc(9/8) in size

    def test_vanishing_sample_variance(self):
        for q in stored()['pair']['zero_variance']:
            self.assertLess(q['sampled_rms_um'], 1e-12)
            self.assertEqual(q['true_rms_um'], .25)
            self.assertAlmostEqual(q['sample_ratio'], 1, places=12)
            self.assertAlmostEqual(q['true_ratio'], rule_area(q['frequency']), places=8)
        x = np.arange(16)
        self.assertLess(a.seen(1., 0., ((1., 0.),)).std(), 1e-12)
        np.testing.assert_allclose(a.height(x+.25, 1., 0.), a.A)     # the height is never rescaled

    def test_interpolation_adds_nothing(self):
        slow, fast = stored()['pair']['interpolation']
        for key in ('fourier', 'straight_lines', 'samples_only'):
            self.assertAlmostEqual(slow[key], fast[key], places=12)
        self.assertEqual(slow['straight_lines'], slow['samples_only'])
        self.assertGreater(fast['true']-fast['fourier'], .9)

    def test_turning_the_pair(self):
        r = stored()['rotated']
        self.assertEqual([q['max_difference_um'] < 1e-12 for q in r['turned']], [True, False, False, True])
        x, y = np.meshgrid(np.arange(17.), np.arange(17.))
        for q in r['oblique']:
            kx, ky = q['cycles_per_um']
            self.assertLess(np.abs(np.sin(2*np.pi*(kx*x+ky*y)+.7)-np.sin(2*np.pi*(3*x+4*y)/16+.7)).max(), 1e-12)
            self.assertAlmostEqual(q['ratio'], rule_area(math.hypot(kx, ky)), places=8)
            self.assertAlmostEqual(q['mesh'][-1]['forward'], q['ratio'], delta=2e-3)
            self.assertAlmostEqual(q['mesh'][-1]['opposite'], q['ratio'], delta=2e-3)


class Rule(unittest.TestCase):
    def test_no_assumption(self):
        for z, scan in ((np.zeros(256), SINGLE), (np.ones(1280), HALF)):
            d = a.recover(z, 0., None, 'point', scan)
            self.assertEqual((d['status'], d['reason'], d['ratio']), ('unresolved', 'no sampling assumption', None))

    def test_flat(self):
        d = a.recover(np.zeros(256), 0., 4, 'point', SINGLE)
        self.assertEqual((d['status'], d['ratio']), ('resolved', 1.))

    def test_forward_model(self):
        c = a.surface(5, 7)
        z, gx, gy = a.on_grid(c, 7, 64)
        self.assertAlmostEqual(z.std(), .25, places=12)
        np.testing.assert_allclose(a.design(7, 'point', ((.25, 0.),)) @ c, z.ravel(), atol=1e-12)
        for got, m in zip((gx, gy), a.gradients(7)):
            np.testing.assert_allclose(m @ c, got.ravel(), atol=1e-12)
        h = 1e-6
        t = 2*np.pi/16*a.modes(7)
        at = lambda x, y: np.r_[0, np.cos(t @ (x, y)), np.sin(t @ (x, y))] @ c
        self.assertAlmostEqual((at(h, 0)-at(-h, 0))/2/h, gx[0, 0], places=6)
        self.assertAlmostEqual((at(0, h)-at(0, -h))/2/h, gy[0, 0], places=6)
        # shifted and averaged scans against direct evaluation
        second = a.design(7, 'point', SHIFTED)[256:] @ c
        self.assertAlmostEqual(second[0], at(.25, .25), places=12)
        u = (np.arange(50)+.5)/50-.5
        mean = np.mean([at(3+du, 2+dv) for du in u for dv in u])
        self.assertAlmostEqual((a.design(7, 'pixel', SINGLE) @ c)[2*16+3], mean, delta=3e-4)
        # at a finer pitch the pixel is narrower
        half = np.mean([at(3+du/2, 2+dv/2) for du in u for dv in u])
        self.assertGreater(abs(half-mean), 1e-3)
        self.assertAlmostEqual((a.design(7, 'pixel', ((.5, 0.),)) @ c)[4*32+6], half, delta=1e-4)

    def test_recovers_and_refuses(self):
        c = a.surface(11, 7)
        y = a.design(7, 'point', SINGLE) @ c
        true = a.truth(c, 7)['true_ratio']
        d = a.recover(y, 0., 7, 'point', SINGLE)
        self.assertEqual(d['status'], 'resolved')
        self.assertAlmostEqual(d['ratio']/true, 1, places=5)
        self.assertEqual(a.recover(y, 0., 4, 'point', SINGLE)['reason'], 'samples contradict the bandwidth')
        self.assertEqual(a.recover(y, 0., 9, 'point', SINGLE)['reason'], 'aliases within the band')
        self.assertEqual(a.recover(a.design(7, 'point', HALF) @ c, 0., 9, 'point', HALF)['status'], 'resolved')

    def test_noise_limit(self):
        y = a.design(4, 'point', SINGLE) @ a.surface(12, 4)
        self.assertEqual(a.recover(y, 1000., 4, 'point', SINGLE)['reason'], 'noise would add too much area')
        d = a.recover(y, 1., 4, 'point', SINGLE)
        self.assertEqual(d['status'], 'resolved')
        self.assertLess(d['noise_adds'], 1e-4)

    def test_residual_limit(self):
        # an added unexplained pattern of known size on either side of 1.5 x 4 + 1 = 7 nm
        m = a.model(4, 'point', SINGLE)
        y = a.design(4, 'point', SINGLE) @ a.surface(13, 4)
        extra = a.design(7, 'point', SINGLE) @ a.surface(14, 7)
        extra -= m.phi @ (m.inverse @ extra)
        extra /= math.sqrt((extra**2).sum()/m.dof)
        self.assertEqual(a.recover(y+extra*.0069, 4., 4, 'point', SINGLE)['status'], 'resolved')
        self.assertEqual(a.recover(y+extra*.0071, 4., 4, 'point', SINGLE)['reason'], 'samples contradict the bandwidth')

    def test_noise_prediction(self):
        # the predicted added area against the average over many noisy scans
        for scan in (SINGLE, SHIFTED):
            clean = a.design(7, 'point', scan) @ a.surface(15, 7)
            m = a.model(7, 'point', scan)
            quiet = m.decide(clean, 0.)[0]['ratio']
            noisy = clean[:, None]+.08*np.random.default_rng(3).standard_normal((len(clean), 1000))
            seen = np.mean([d['ratio'] for d in m.decide(noisy, 80.)])/quiet-1
            predicted = m.decide(clean, 80.)[0]['noise_adds']
            self.assertGreater(predicted, .002)
            self.assertAlmostEqual(predicted/seen, 1, delta=.15)

    def test_pair_under_an_assumption(self):
        by = {(q['frequency'], q['assumed_modes'], q['scan']): q for q in stored()['pair']['recoverability']}
        names = list(a.SCANS)
        for (f, k, s), q in by.items():
            if k is None:
                self.assertEqual(q['status'], 'unresolved')
        # false resolutions when the assumption is wrong
        self.assertAlmostEqual(by[1.125, 4, names[0]]['ratio'], rule_area(.125), places=9)
        self.assertAlmostEqual(by[1.125, 14, names[1]]['ratio'], rule_area(.875), places=6)
        self.assertEqual(by[1.125, 4, names[1]]['reason'], 'samples contradict the bandwidth')
        self.assertEqual(by[.125, 14, names[0]]['reason'], 'aliases within the band')
        self.assertEqual(by[.125, 14, names[1]]['status'], 'resolved')


class Saved(unittest.TestCase):
    def test_counts_add_up(self):
        e = stored()['evaluation']
        cells = e['cells']
        self.assertEqual(len(cells), 4*4*3*3*5)
        self.assertTrue(all(c['simulations'] == 48 == c['resolved']+c['unresolved'] for c in cells))
        for name, keep in (('in_band', lambda c: c['band_modes'] <= c['assumed_modes']),
                           ('out_of_band', lambda c: c['band_modes'] > c['assumed_modes']),
                           ('matched_band', lambda c: c['band_modes'] == c['assumed_modes'])):
            for key in ('simulations', 'resolved', 'unresolved', 'within_budget', 'false_resolutions'):
                self.assertEqual(e[name][key], sum(c[key] for c in cells if keep(c)), (name, key))
        claiming = [c for c in cells if c['in_band'] and c['resolved']]
        self.assertEqual(e['in_band_cells_claiming'], len(claiming))
        self.assertEqual(e['in_band_cells_below_95'], sum(c['within_budget'] < .95*c['resolved'] for c in claiming))
        self.assertEqual(e['lowest_cell_fraction'], min(c['within_budget']/c['resolved'] for c in claiming))

    def test_cells_from_seeds(self):
        cells = {(c['band_modes'], c['assumed_modes'], c['acquisition'], c['scan'], c['noise_nm']): c
                 for c in stored()['evaluation']['cells']}
        names = list(a.SCANS)
        worst = min((c for c in cells.values() if c['in_band'] and c['resolved']), key=lambda c: c['fraction_within'])
        picked = [(4, 4, 'point', names[0], 0.), (7, 4, 'point', names[0], 0.),
                  tuple(worst[k] for k in ('band_modes', 'assumed_modes', 'acquisition', 'scan', 'noise_nm'))]
        for k, assumed, how, name, sd in picked:
            seeds = [8210000+1000*a.MODES.index(k)+i for i in range(48)]
            c = np.column_stack([a.surface(s, k) for s in seeds])
            j, q = names.index(name), a.NOISE.index(sd)
            y = a.design(k, how, a.SCANS[name]) @ c
            y = y+sd/1000*np.stack([np.random.default_rng([8230000, s, j, q]).standard_normal(len(y)) for s in seeds], 1)
            got = a.model(assumed, how, a.SCANS[name]).decide(y, sd)
            resolved = [i for i, d in enumerate(got) if d['status'] == 'resolved']
            good = sum(abs(got[i]['ratio']/a.truth(c[:, i], k)['true_ratio']-1) <= .02 for i in resolved)
            cell = cells[k, assumed, how, name, sd]
            self.assertEqual((cell['resolved'], cell['within_budget']), (len(resolved), good))

    def test_surfaces_file(self):
        with (a.OUT/'surfaces.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 192)
        self.assertEqual(len({r['seed'] for r in rows}), 192)
        for r in rows:          # every row against a coarser quadrature
            _, gx, gy = a.on_grid(a.surface(int(r['seed']), int(r['band_modes'])), int(r['band_modes']), 256)
            self.assertAlmostEqual(float(r['true_ratio']), np.sqrt(1+gx**2+gy**2).mean(), delta=5e-8, msg=r['seed'])
        for r in rows[::37]:
            want = a.truth(a.surface(int(r['seed']), int(r['band_modes'])), int(r['band_modes']))
            for k, v in want.items():
                self.assertAlmostEqual(float(r[k]), v, places=9, msg=k)
        ref = stored()['evaluation']['reference']
        self.assertEqual(ref['mesh_worst_error']['512'],
                         max(abs(float(r['mesh_512'+d])/float(r['true_ratio'])-1) for r in rows for d in ('', '_opposite')))
        self.assertTrue(3.5 < min(ref['mesh_error_factor']) and max(ref['mesh_error_factor']) < 4.5)
        for r in stored()['evaluation']['interpolation']:
            e = [float(q['interpolated_ratio'])/float(q['true_ratio'])-1 for q in rows if int(q['band_modes']) == r['band_modes']]
            self.assertAlmostEqual(min(e), r['least_error'], places=12)
            self.assertAlmostEqual(max(e), r['greatest_error'], places=12)

    def test_scans_file(self):
        with (a.OUT/'scans.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 192*5)          # one, two and two scans
        self.assertEqual(set(rows[0]), {'seed', 'acquisition', 'scan', 'noise_nm', 'pitch_um', 'origin_um', 'rms_nm',
                                        'slope_rms', 'area_forward', 'area_opposite'})
        r = rows[1]
        y = a.design(4, 'point', ((float(r['pitch_um']), float(r['origin_um'])),)) @ a.surface(int(r['seed']), 4)
        for k, v in a.scan_record(y, float(r['pitch_um'])).items():
            self.assertAlmostEqual(float(r[k]), v, places=12)

    def test_earlier_files_unchanged(self):
        for name, digest in KEPT.items():
            self.assertEqual(hashlib.sha256((HERE/name).read_bytes()).hexdigest(), digest, name)
        self.assertEqual(set(read(HERE/'bundle')), {'footprint_m2', 'rms_height_m', 'pitch_m', 'geometric_area_ratio'})


class Page(unittest.TestCase):
    def test_page_and_figure_are_current(self):
        data = page.page_data(stored())
        head, tail = (HERE/'alias.in').read_text().split('/*DATA*/null')
        text = (a.OUT/'index.html').read_text()
        self.assertTrue(text.startswith(head) and text.endswith(tail))
        shown = json.loads(text[len(head):len(text)-len(tail)])
        self.assertEqual(shown['frequencies'], [.125, 1.125])
        self.assertEqual(shown['assumed_cycles_per_um'], [None, .25, .875])
        np.testing.assert_allclose(shown['true'], [rule_area(f) for f in a.PAIR], rtol=1e-10)
        for got, want in zip(shown['states'], data['states']):
            self.assertEqual([s['reason'] for r in got['surfaces'] for s in r],
                             [s['reason'] for r in want['surfaces'] for s in r])
            self.assertAlmostEqual(got['max_difference_um'], want['max_difference_um'], delta=1e-12)
            for x, y in zip(got['samples'], want['samples']):
                for p, q in zip(x, y):
                    np.testing.assert_allclose(p, q, atol=2e-6)
        figure = (a.OUT/'pair.svg').read_text()
        self.assertEqual(figure, page.figure(shown))
        self.assertIn('ambiguous, 1.019 or 1.944', figure)

    @unittest.skipUnless(shutil.which('node'), 'needs Node to run the page words')
    def test_page_words(self):
        text = (a.OUT/'index.html').read_text()
        data = text[text.index('const D='):text.index(',$=')]
        code = data+';const t=v=>v.toFixed(3);'+text[text.index('function words'):text.index('function plot')]
        code += 'console.log(JSON.stringify(D.states.map(q=>[0,1,2].map(k=>[0,1].map(w=>words(q,k,w))))))'
        got = json.loads(subprocess.run(['node', '-e', code], capture_output=True, text=True, check=True).stdout)
        self.assertEqual(got[0][0][0][0], 'Area ambiguous: 1.019 or 1.944 × footprint')
        self.assertIn('Unresolved without a sampling assumption', got[0][0][0][1])
        self.assertEqual(got[0][1][1][0], '1.019 × footprint, if nothing is above 0.25 cycles/μm')
        self.assertIn('Wrong: the scanned surface has 1.944', got[0][1][1][1])
        self.assertIn('This matches', got[0][1][0][1])
        self.assertEqual(got[3][0][0][0], 'Area ambiguous: 1.019 or 2.904 × footprint')
        self.assertEqual(got[3][0][1][0], 'Area ambiguous without a sampling assumption')
        self.assertIn('1.875 cycles/μm', got[3][0][0][1])
        self.assertIn('2250 nm RMS, area 14.390', got[1][0][0][1])
        self.assertNotIn('would copy', got[4][0][0][1])
        for q, state in enumerate(got):
            self.assertTrue(all('ambiguous' in state[0][w][0] for w in (0, 1)), q)


class Readme(unittest.TestCase):
    def test_quoted_numbers(self):
        text = ' '.join((HERE/'NOTES.md').read_text().split())
        r = stored()
        e, p = r['evaluation'], r['pair']
        for f, v in zip(a.PAIR, p['ratio_elliptic']):
            self.assertIn(f'{v:.3f}', text)
        for name in ('in_band', 'out_of_band'):
            t = e[name]
            self.assertIn(f"{t['resolved']:,} of {t['simulations']:,}", text)
            self.assertIn(f"{t['false_resolutions']:,}", text)
        self.assertIn(f"{e['in_band_cells_claiming']-e['in_band_cells_below_95']} of {e['in_band_cells_claiming']}", text)
        self.assertIn(f"{100*e['in_band']['worst_error']:.1f}%", text)
        fourier, lines = ([row[k] for row in p['interpolation']] for k in ('fourier', 'straight_lines'))
        for pair in (fourier, lines):
            self.assertAlmostEqual(*pair, delta=1e-9)
        self.assertIn(f'Fourier interpolation gives {fourier[0]:.3f} for both, straight lines {lines[0]:.3f}.', text)
        claiming = [c for c in r['cells'] if c['in_band'] and c['resolved']] if 'cells' in r else \
            [c for c in e['cells'] if c['in_band'] and c['resolved']]
        self.assertIn(f"resolved only {min(c['resolved'] for c in claiming)} of its 48", text)
        full = max(c['interval_95'][0] for c in claiming if c['within_budget'] == c['resolved'] == 48)
        self.assertIn(f'a lower 95% limit of {100*full:.1f}%', text)
        fast = [c for c in p['recoverability'] if c['frequency'] == a.PAIR[1] and c['assumed_modes'] == 14 and c['status'] == 'resolved']
        self.assertEqual([c['scan'] for c in fast], ['plus 0.5 um scan'])
        self.assertIn(f"the same wave is reported as {fast[0]['ratio']:.3f}", text)
        for c in e['by_assumption_and_scan']:
            if c['resolved']:
                self.assertIn(f"{c['resolved']:,} of {c['simulations']:,}", text)
        for x in re.findall(r'\]\(((?!http)[^)#]+)\)', (HERE/'NOTES.md').read_text()):
            self.assertTrue((HERE/x).exists(), x)

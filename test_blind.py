import csv
import json
import math
import re
import shutil
import subprocess
import unittest
from pathlib import Path
import numpy as np
import alias as a
import blind
import construct
import demo_page
import verify

HERE = Path(__file__).resolve().parent
SETTINGS = json.loads((HERE/'blind-settings.json').read_text())
RESULT = json.loads((HERE/'blind'/'results.json').read_text())
CONDITION = {c['id']: c for c in SETTINGS['conditions']}


def rows(name='rows'):
    with (HERE/'blind'/f'{name}.csv').open() as stream:
        return list(csv.DictReader(stream))


class Construction(unittest.TestCase):
    def test_samples_match_the_fitted_matrix(self):
        scan = ((1., .375),)
        for how in ('point', 'pixel', 'blur'):
            waves = a.modes(6).astype(float)
            x = a.surface(5, 6)
            got = blind.sample(waves, x[1:len(waves)+1], x[len(waves)+1:], how, *scan[0])
            np.testing.assert_allclose(got, a.design(6, how, scan) @ x, atol=1e-14)

    def test_rms_and_ripple(self):
        for c in SETTINGS['conditions']:
            waves, cos, sin = construct.terms(SETTINGS, c, SETTINGS['seeds'][0])
            extra = c['added_component']
            n = len(a.modes(c['surface_modes_K']))
            self.assertAlmostEqual(math.sqrt((cos[:n]**2+sin[:n]**2).sum()/2)*1000, c['rms_nm'], places=9)
            self.assertEqual(len(waves), n+bool(extra))
            if extra:
                self.assertAlmostEqual(math.hypot(cos[-1], sin[-1])/math.sqrt(2)*1000, extra['ripple_rms_nm'])

    def test_noise_streams(self):
        for c in SETTINGS['conditions']:
            one = construct.noise(SETTINGS, c, 307178, 0, 256)
            np.testing.assert_array_equal(one, construct.noise(SETTINGS, c, 307178, 0, 256))
            self.assertFalse(np.allclose(one, construct.noise(SETTINGS, c, 307178, 1, 256)))
        z = np.array([construct.noise(SETTINGS, CONDITION['C6'], s, 0, 256) for s in range(400)])
        self.assertAlmostEqual(z.std()/14, 1, delta=.05)
        lines = z.reshape(400, 16, 16)
        self.assertAlmostEqual(np.mean(lines[:, :, 0]*lines[:, :, 9])/14**2, .65, delta=.06)

    def test_reference_area(self):
        for f in a.PAIR:
            waves = np.array([[f*16, 0.]])
            got = blind.reference(waves, np.array([0.]), np.array([a.A]))['true_ratio']
            self.assertAlmostEqual(got, blind.arc_area(f), places=12)


class Rerun(unittest.TestCase):
    def test_run_condition_gives_the_saved_rows(self):
        """The study's own path again, on two seeds of three conditions, against the saved files."""
        seeds = SETTINGS['seeds'][:2]
        saved = {name: rows(name) for name in ('rows', 'surfaces', 'scans')}
        for cid in ('C2', 'C5', 'C7'):
            got = blind.run_condition(SETTINGS, CONDITION[cid], construct, seeds)
            for name, want in saved.items():
                mine = [q for q in want if q['condition'] == cid and int(q['seed']) in seeds]
                self.assertEqual(len(got[name]), len(mine), (cid, name))
                for new, old in zip(got[name], mine):
                    for key, value in new.items():
                        if isinstance(value, float):
                            self.assertAlmostEqual(value, float(old[key]), delta=1e-9*max(1, abs(value)),
                                                   msg=(cid, name, key))
                        else:
                            self.assertEqual('' if value is None else str(value), old[key], (cid, name, key))
            stored = next(c for c in RESULT['conditions'] if c['id'] == cid)
            for rung, hidden in got['hidden'].items():
                self.assertEqual(hidden['count'], stored['rungs'][rung]['hidden']['count'], (cid, rung))

    def test_rule_of_the_verdict(self):
        self.assertEqual([blind.inside(c) for c in SETTINGS['conditions']], [True]*4+[False, True, False])
        self.assertFalse(blind.inside(dict(surface_modes_K=4, assumed_modes=6, added_component={})))
        for good, want in ((95, 'met'), (94, 'failed')):
            self.assertEqual(blind.verdict(True, dict(resolved=100, within_budget=good)), want)


class Results(unittest.TestCase):
    def test_second_route_gives_the_headline(self):
        """Independent surfaces, matrices and rule on every surface of two conditions and a sample of the rest."""
        for cid, c in CONDITION.items():
            seeds = SETTINGS['seeds'] if cid in ('C4', 'C7') else SETTINGS['seeds'][::13]
            n, wrong, gap, truth = verify.compare(SETTINGS, c, seeds)
            self.assertEqual((n, wrong), (len(seeds), []), cid)
            self.assertLess(gap, 1e-9)
            self.assertLess(truth, 1e-6)

    def test_counts_from_rows(self):
        every = rows()
        for c in RESULT['conditions']:
            for name, r in c['rungs'].items():
                mine = [q for q in every if q['condition'] == c['id'] and q['rung'] == name]
                done = [float(q['rel_error']) for q in mine if q['status'] == 'resolved']
                self.assertEqual((len(mine), len(done), sum(abs(e) <= .02 for e in done)),
                                 (64, r['resolved'], r['within_budget']))
        inside = [c for c in RESULT['conditions'] if c['inside_assumption']]
        self.assertEqual([c['id'] for c in inside], ['C1', 'C2', 'C3', 'C4', 'C6'])
        self.assertEqual(sum(c['rungs']['as set']['within_budget'] for c in inside), 320)
        self.assertTrue(all(c['rungs']['as set']['verdict'] == 'met' for c in inside))
        self.assertFalse(any(r['noise would add too much area'] for c in RESULT['conditions'] for r in c['rungs'].values()))
        self.assertEqual(len(rows('surfaces')), 448)

    def test_pair(self):
        p = RESULT['pair']
        self.assertLess(p['max_difference_um'], 1e-12)
        for q in p['area']:
            self.assertAlmostEqual(q['gauss_legendre']/q['elliptic'], 1, delta=1e-6)
            self.assertAlmostEqual(q['gauss_legendre']/q['adaptive_simpson'], 1, delta=1e-6)
        for q in p['shifted']:
            self.assertLess(q['restored_difference_um'], 1e-12)
            if q['origin_um']:
                self.assertGreater(q['same_phase_difference_um'], .2)
                self.assertGreater(q['restored_at_origin_0_um'], .2)

    def test_hidden_wave_leaves_the_samples(self):
        scan = blind.scan_tuple(CONDITION['C7'], 16.)
        q = blind.hidden_waves(6, 'point', scan)
        self.assertIn([13, 3], q.tolist())
        refined = blind.hidden_waves(6, 'point', scan+((.5, 0.),))
        self.assertNotIn([13, 3], refined.tolist())
        wave = np.array([[13., 3.]])
        u = np.linalg.qr(a.design(6, 'point', scan))[0]
        z = blind.sample(wave, np.array([.1]), np.array([.07]), 'point', *scan[0])
        self.assertLess(np.abs(z-u @ (u.T @ z)).max(), 1e-12)


class Text(unittest.TestCase):
    def test_article_tables(self):
        text = (HERE/'article.md').read_text()
        for c in RESULT['conditions']:
            r = c['rungs']['as set']
            line = next(x for x in text.splitlines() if x.startswith(f"| {c['id']} | ") and ' of 64 |' in x)
            cells = [v.strip() for v in line.split('|')[3:6]]
            self.assertEqual(cells[0], f"{r['resolved']} of 64")
            if not r['resolved']:
                self.assertEqual(cells[1:], ['none', 'none'])
                continue
            self.assertEqual(cells[1], str(r['within_budget']))
            digits = 1 if r['worst_error'] > .1 else 2
            self.assertEqual(cells[2], f"{100*r['worst_error']:.{digits}f}%")
        for c in RESULT['conditions']:
            want = [str(c['rungs'][n]['hidden']['count']) if n in c['rungs'] else 'already in the set'
                    for n in blind.RUNGS]
            self.assertIn(f"| {c['id']} | {' | '.join(want)} |", text)

    def test_article_and_readme_numbers(self):
        article, readme = ((HERE/f).read_text() for f in ('article.md', 'NOTES.md'))
        every = rows()

        def pick(c, rung='as set'):
            return [q for q in every if q['condition'] == c and q['rung'] == rung]
        low, high = sorted(f"{-100*f(float(q['rel_error']) for q in pick('C7')):.1f}" for f in (min, max))
        self.assertIn(f'between {low}% and {high}% too small', article)
        self.assertIn(f'every area was {low}% to {high}% too small', readme)
        self.assertEqual(sum(q['status'] == 'resolved' for q in pick('C7')), 64)
        worst = max(c['rungs']['as set']['worst_error'] for c in RESULT['conditions'] if c['inside_assumption'])
        for text in (article, readme):
            self.assertIn(f'320 of 320 resolved', text)
            self.assertIn(f'{100*worst:.2f}% off', text)
        for c, lo, hi in (('C7', '1.4', '1.8'), ('C5', '7', '20')):
            got = [float(q['residual_nm']) for q in pick(c)]
            self.assertEqual((f'{min(got):.{lo.count(".")}f}', f'{max(got):.{hi.count(".")}f}'), (lo, hi))
            self.assertIn(f'{lo} to {hi} nm', article)
        self.assertLess(max(abs(float(q['rel_error'])) for q in pick('C5')), .003)
        self.assertLess(max(c['power_outside_assumed'] for c in RESULT['conditions'] if c['id'] == 'C5'), .0049)
        five = next(c for c in RESULT['conditions'] if c['id'] == 'C5')
        self.assertIn(f"add only {100*(five['true_ratio'][0]-1):.1f} to {100*(five['true_ratio'][1]-1):.1f}%", article)
        for name in blind.RUNGS[1:]:
            self.assertEqual(sum(q['status'] == 'resolved' for q in pick('C7', name)), 0)
            self.assertFalse(any(q['status'] == 'resolved' for q in pick('C5', name)))
        p = RESULT['pair']
        for v in (f"{1000*p['shifted'][2]['same_phase_difference_um']:.0f} nm",
                  f"{p['pixel'][0]['gains'][0]:.3f}", f"−{-p['pixel'][0]['gains'][1]:.3f}",
                  *(f"{q['partner_area_ratio']:.3f}" for q in p['refined'][:3])):
            self.assertIn(v, article)

    def test_exploratory_numbers(self):
        f = {(q['condition'], q['rung']): q for q in json.loads((HERE/'blind'/'followup.json').read_text())['rows']}
        for rung in ('as set', 'plus shifted'):
            self.assertEqual(f['C7', rung]['refused'], {'aliases within the band': 64})
        for rung in ('plus half pitch', 'plus quarter pitch'):
            self.assertEqual(f['C7', rung]['within_budget'], 64)
            self.assertLess(f['C7', rung]['worst_error'], .0003)
        self.assertEqual(f['C5', 'as set']['within_budget'], 64)
        self.assertLess(f['C5', 'as set']['worst_error'], .0002)

    def test_links(self):
        for name in ('NOTES.md', 'article.md', 'BLIND.md'):
            for x in re.findall(r'\]\(((?!http)[^)#]+)\)', (HERE/name).read_text()):
                self.assertTrue((HERE/x).exists(), x)


class Demo(unittest.TestCase):
    def test_page_is_current_and_offline(self):
        text = (HERE/'demo'/'index.html').read_text()
        head, tail = (HERE/'demo.in').read_text().split('/*DATA*/null')
        self.assertTrue(text.startswith(head) and text.endswith(tail))
        self.assertEqual(json.loads(text[len(head):len(text)-len(tail)]), demo_page.data())
        for word in ('fetch(', 'XMLHttpRequest', '<script src', '@import'):
            self.assertNotIn(word, text)

    @unittest.skipUnless(shutil.which('node'), 'needs Node to run the page calculation')
    def test_page_calculation(self):
        text = (HERE/'demo'/'index.html').read_text()
        code = (text[text.index('const D='):text.index(',$=')]+';'
                + text[text.index('const f3='):text.index('const read=')])
        cases = [(p, s, t, r, k) for p in (1, .8, .5, .4, .25) for s in (0, .25, .7) for t in (0, .5)
                 for r in ('named', 'copy') for k in ('point', 'pixel')]
        code += (f'console.log(JSON.stringify({json.dumps(cases)}.map(c=>{{const s=compute(...c);'
                 'return[s.difference_um,s.difference_by_scan_um,s.area,s.fast]})))')
        got = json.loads(subprocess.run(['node', '-'], input=code, capture_output=True, text=True, check=True).stdout)
        for (p, s, t, rival, kind), (diff, each, area, fast) in zip(cases, got):
            slow, f = a.PAIR[0], a.PAIR[1] if rival == 'named' else a.PAIR[0]+1/p
            amp, phase = a.A, a.PHASE
            if rival == 'copy':
                amp = a.A*a.gain(slow, kind, p)/a.gain(f, kind, p)
                phase = a.PHASE-2*math.pi*s
            want = []
            for o in [s*p]+([(s+t)*p] if t else []):
                x = o+np.arange(int((16-o)/p+1e-9)+1)*p
                want.append(float(np.max(np.abs(a.gain(slow, kind, p)*a.height(x, slow)
                                                - a.gain(f, kind, p)*a.height(x, f, phase, amp)))))
            np.testing.assert_allclose(each, want, atol=1e-9, err_msg=str((p, s, t, rival, kind)))
            self.assertAlmostEqual(diff, max(want), delta=1e-9)
            self.assertAlmostEqual(fast['f'], f)
            self.assertAlmostEqual(area[1]/a.continuum(f, abs(amp)), 1, delta=1e-7)
            if rival == 'copy':
                self.assertLess(want[0], 1e-9)


if __name__ == '__main__':
    unittest.main()

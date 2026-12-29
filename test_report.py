"""Cross-check the reader-facing results against the original simulation."""
import csv
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import sys
import unittest

HERE = Path(__file__).resolve().parent
REPORT = HERE / 'report'


def rows(path):
    with (HERE / path).open() as stream:
        return list(csv.DictReader(stream))


class LocalLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == 'a' and 'href' in dict(attrs):
            self.links.append(dict(attrs)['href'])


class Report(unittest.TestCase):
    def test_numbers_follow_from_results(self):
        subprocess.run([sys.executable, 'report/quoted.py', '--check'], cwd=HERE, check=True,
                       capture_output=True, text=True)

    def test_headlines(self):
        facts = json.loads((REPORT/'numbers.json').read_text())['numbers']
        for path in ('README.md', 'article.md', 'report/report.md', 'report/summary.md'):
            text = (HERE/path).read_text()
            for key in ('within tolerance among resolved in band', 'largest absolute relative error in band'):
                self.assertIn(facts[key]['text'], text)
            for endpoint in facts['C7 shortfall range in percent']['text'].split(' to '):
                self.assertIn(endpoint, text)

    def test_primary_figure(self):
        saved = [r for r in rows('blind/rows.csv') if r['rung']=='as set']
        figure = rows('report/data/06-errors.csv')
        self.assertEqual(len(saved), len(figure))
        for r,q in zip(saved, figure):
            for k in ('condition','seed','status'):
                self.assertEqual(r[k], q[k])
            self.assertAlmostEqual((float(r['ratio']) / float(r['true_ratio'])-1)*100,
                                   float(q['error_pct']), places=10)

    def test_extra_scans(self):
        tests = rows('report/data/11-scans.csv')
        saved = [r for r in rows('blind/rows.csv') if r['condition']=='C7']
        self.assertCountEqual([(r['seed'], r['rung'], r['status'], float(r['residual_nm'])) for r in tests],
                              [(r['seed'], r['rung'], r['status'], float(r['residual_nm'])) for r in saved])
        for r in tests:
            self.assertEqual(float(r['residual_nm']) > float(r['limit_nm']), r['status']=='unresolved')

    def test_links_and_figures(self):
        for path in [HERE/'README.md', HERE/'article.md', *REPORT.rglob('*.md')]:
            for link in re.findall(r'\]\(([^)#]+)\)', path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(), f'{path.name}: {link}')
        for path in REPORT.glob('*.html'):
            parser = LocalLinks()
            parser.feed(path.read_text())
            for link in parser.links:
                if not link.startswith(('http','#')):
                    self.assertTrue((REPORT/link.split('#')[0]).exists(), f'{path.name}: {link}')
        for path in (REPORT/'figures').glob('*.svg'):
            self.assertTrue(path.with_suffix('.png').is_file())
            if path.stem[0] != 'a':
                self.assertTrue(path.with_suffix('.excalidraw').is_file() or (REPORT/'data'/f'{path.stem}.csv').is_file())

    def test_article_figures_share_a_table(self):
        shown = ''.join((HERE/name).read_text() for name in ('article.md', 'README.md', 'report/summary.md'))
        for path in (REPORT/'figures').glob('a[0-9]*.svg'):
            name = path.stem[1:]
            self.assertTrue((REPORT/f'data/{name}.csv').exists() or (REPORT/f'figures/{name}.excalidraw').exists(), path.name)
            self.assertIn(path.stem, shown)

    def test_ripple_and_its_double_agree_at_the_scan(self):
        for r in rows('report/data/09-fold.csv'):
            if r['sampled'] == '1':
                self.assertAlmostEqual(float(r['true_nm']), float(r['taken_for_nm']), places=9)


if __name__ == '__main__':
    unittest.main()

import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from texture import area, wave, integral, random_map, export, read, RMS, SIDE


class Geometry(unittest.TestCase):
    def test_tilt(self):
        y, x = np.indices((4, 7))
        for z, ratio in [(0*x, 1), (2*x+3*y, np.sqrt(14))]:
            for h in (z, z.T, z+42):
                for swap in (True, False):
                    self.assertAlmostEqual(area(h, 1, swap), ratio * 18, delta=1e-12)
                    self.assertAlmostEqual(area(h*1e-6, 1e-6, swap)*1e12, ratio*18, delta=1e-12)

    def test_refine(self):
        for cycles in (2, 8):
            ref = integral(cycles)
            errors = []
            for n in (64, 128, 256, 512):
                z = wave(n, cycles)
                self.assertAlmostEqual(z[:-1, :-1].std()/RMS, 1, places=12)
                errors.append(abs(area(z, SIDE/n)/SIDE**2 - ref))
            self.assertTrue(all(b < .3*a for a,b in zip(errors, errors[1:])))
            self.assertLess(errors[-1], 0.0003)

    def test_alias(self):
        self.assertGreater(integral(8), integral(2))
        self.assertLess(area(wave(8, 8), SIDE/8), area(wave(8, 2), SIDE/8))

    def test_seed(self):
        a = random_map(10, .7e-6)
        np.testing.assert_array_equal(a, random_map(10, .7e-6))
        self.assertAlmostEqual(a[:-1, :-1].std()/RMS, 1)
        np.testing.assert_array_equal(a[0], a[-1])

    def test_invalid(self):
        for x, p in [([1],1), ([[1,np.nan],[0,2]],1), (np.eye(3), 0)]:
            with self.assertRaises(ValueError):
                area(x, p)

    def test_bundle(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            export(root)
            self.assertGreater(read(root)['geometric_area_ratio'], 1)
            for name in ('manifest', 'surface'):
                f = root/(name+'.json')
                saved = f.read_text()
                f.write_text(saved.replace('"m"', '"nm"') if name=='manifest' else '{}')
                with self.assertRaises(ValueError):
                    read(root)
                f.write_text(saved)

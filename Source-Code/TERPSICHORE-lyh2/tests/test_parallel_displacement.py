"""Cross-check grouped PARVEC contractions against a scalar sum."""
from types import SimpleNamespace
import unittest

import numpy as np

from terpsichore.parallel_displacement import parallel_displacement


class TestParallel(unittest.TestCase):
    def test_rational_surface_floor_and_sign(self):
        f = SimpleNamespace(ni=1, s=np.array([0., 1.]), modelk=0,
                            m=np.array([1]), n=np.array([1]), ql=np.array([0.]),
                            pp=np.array([1]), ftp=np.array([1]), fpp=np.array([1]))
        c = np.ones((1, 12, 1, 1))
        z = np.array([0., 1., 0.])
        self.assertEqual(parallel_displacement(f, z, c)[0, 0], 1.e12)
        self.assertTrue(f.rmu_regularized[0, 0])
        f.n[:] = 0
        for value, floored in ((-5.e-13, True), (-1.e-12, False), (1.e-12, False)):
            f.fpp = np.array([value])
            self.assertEqual(parallel_displacement(f, z, c)[0, 0], 1./(1.e-12 if floored else value))
            self.assertEqual(f.rmu_regularized[0, 0], floored)
        f.fpp[0] = np.inf
        with self.assertRaisesRegex(ValueError, "resonance"):
            parallel_displacement(f, z, c)

    def test_scalar_reconstruction(self):
        f = SimpleNamespace(ni=2, s=np.array([0., .5, 1., 2.]), modelk=0,
                            m=np.array([1, 3]), n=np.array([2, -1]),
                            ql=np.array([.5, 0.]), pp=np.array([2., -3.]),
                            ftp=np.array([.5, 2.]), fpp=np.array([1., 3.]))
        z = np.arange(14, dtype=float).reshape(7, 2)
        c = np.random.default_rng(41).normal(size=(2, 12, 2, 2))
        result = parallel_displacement(f, z, iter(c))
        np.testing.assert_array_equal(f.rmu_regularized, [[True, False], [False, False]])
        for i, h in enumerate((.25, .75)):
            for l in range(2):
                source = 0.
                for r in range(2):
                    a = c[i, 7, l, r] / f.pp[i]
                    b = c[i, 8, l, r]
                    source -= .5/h**f.ql[r] * (
                        (a-(4+f.ql[r]/h)*b)*z[2*i, r] +
                        (a+(4-f.ql[r]/h)*b)*z[2*i+2, r])
                    source += f.m[l]*c[i, 10, l, r]*z[2*i+1, r]/f.ftp[i]
                den = f.m[l]*f.fpp[i]-f.n[l]*f.ftp[i]
                np.testing.assert_allclose(result[i, l], source/(den or 1.e-12))
        f.pp[0] = 0.
        self.assertIsNone(parallel_displacement(f, z, None))
        f.pp[0] = 2.
        f.modelk = 1
        self.assertIsNone(parallel_displacement(f, z, None))

"""Analytic cell tests independent of the upstream assembly binary."""
from types import SimpleNamespace
import unittest

import numpy as np

from terpsichore.elements import assemble


def fields(vacuum=False, modelk=1):
    n = 4 if vacuum else 2
    return SimpleNamespace(
        ni=2, m=np.array([1, 2]), n=np.array([1, -1]), ql=np.zeros(2),
        s=np.arange(n+1)/2, iota=np.zeros(2), pressure=np.array([2., 1.]),
        ftp=np.ones(3), fpp=np.zeros(3), ci=np.ones(2), cj=np.zeros(2),
        ftpp=np.zeros(2), fppp=np.zeros(2), walf=4., shift=-.001,
        modelk=modelk,
    )


def coeffs(f):
    for i in range(len(f.s)-1):
        if i < f.ni:
            c = np.zeros((12, 2, 2))
            c[0] = np.eye(2)
            c[8] = c[10] = -np.eye(2)
            if f.modelk > 1:
                c[11] = [[.1, .2], [.3, .4]]
        else:
            c = [None, -np.eye(2), np.zeros((2, 2)), -np.eye(2),
                 np.zeros((2, 2)), np.zeros((2, 2)), -np.eye(2)] + [None]*5
        yield c


class TestElements(unittest.TestCase):
    def test_fixed_exact(self):
        f = fields()
        p = assemble(f, coeffs(f))
        # T1=-1, 2/ds=4. Each harmonic contributes
        # (2*X1 - m*Y0)^2 + (2*X1 + m*Y1)^2 to W.
        q = np.array([0., 0., 2., 3., 4., 5., -1., 2., 0., 0.])
        expected = (8-2)**2 + (10-6)**2 + (8-1)**2 + (10+4)**2
        np.testing.assert_equal(q @ p.W.matvec(q), expected)
        np.testing.assert_equal(q @ p.K.matvec(q), 2**2+3**2+(-1)**2+2**2+.5*(4**2+5**2))
        np.testing.assert_equal(p.energy(q)["wpsi"], [(8-2)**2 + (10-6)**2,
                                                       (8-1)**2 + (10+4)**2])
        np.testing.assert_equal(p.W.B[0], 2*np.eye(2))
        np.testing.assert_equal(p.W.B[-1], 4*np.eye(2))
        np.testing.assert_equal(p.W.C, 0.)
        np.testing.assert_equal(p.K.E, 0.)
        np.testing.assert_equal(p.K.G, 0.)

    def test_vacuum_interface_and_wall(self):
        f = fields(True, modelk=2)
        p = assemble(f, coeffs(f))
        # Interior vacuum nodes are massless; at the interface only the
        # plasma-side contribution to K survives.
        np.testing.assert_equal(p.K.B[2], 0.25*np.eye(2))
        np.testing.assert_equal(p.K.B[3:], 0.)
        np.testing.assert_equal(p.K.D[2:], 0.)
        np.testing.assert_equal(p.K.E[0], 0.)
        np.testing.assert_equal(p.K.E[1], -.5*np.array([[.1, .2], [.3, .4]]))
        np.testing.assert_equal(p.K.G[0], p.K.E[1].T)
        np.testing.assert_equal(p.K.G[1], p.K.E[1].T)
        np.testing.assert_equal(p.W.B[2], (4. + 17./4.)*np.eye(2))
        np.testing.assert_equal(p.W.C[2], -15./4.*np.eye(2))
        np.testing.assert_equal(p.W.D[2], np.diag([2., 5.]))
        np.testing.assert_equal(p.W.E[2], np.diag([2., 4.]))
        np.testing.assert_equal(p.W.G[2], -np.diag([2., 4.]))
        np.testing.assert_equal(p.W.G[3], 0.)
        np.testing.assert_equal(p.W.C[3], 0.)
        np.testing.assert_equal(p.W.B[-1], 4*np.eye(2))

    def test_native_mode_products_are_widened(self):
        f = fields(True)
        f.n = np.array([50000, -50000], dtype=np.int32)
        p = assemble(f, coeffs(f))
        np.testing.assert_array_equal(p.W.D[-1], np.diag([2500000001., 2500000004.]))

    def test_nonuniform_vacuum_and_m1(self):
        f = fields(True)
        f.s[3] = 1.125
        f.ql[0] = .5
        p = assemble(f, coeffs(f))
        # C9 is prescribed as zero here, so include only the explicit
        # ql contribution from the derivative cross term in LHSMAT.
        self.assertAlmostEqual(p.W.B[1, 0, 0], 4/.25 - 1/.25**2 + 4/.75 + 1/.75**2)
        self.assertAlmostEqual(p.K.B[1, 0, 0], .25/.25 + .25/.75)
        self.assertAlmostEqual(p.W.C[2, 0, 0], -(16**2 - 1)*.25/4.)
        q = np.arange(p.size, dtype=float)
        q[:2] = q[-2:] = 0.
        np.testing.assert_allclose(p.energy(q)["wp"], q @ p.W.matvec(q))

    def test_invalid_input(self):
        f = fields()
        with self.assertRaisesRegex(ValueError, "intervals"):
            assemble(f, [])
        with self.assertRaisesRegex(ValueError, "length"):
            assemble(f, [[0.]])
        f.ci[:] = 0
        with self.assertRaisesRegex(ValueError, "determinant"):
            assemble(f, coeffs(f))
        f.s[1] = 0.
        with self.assertRaisesRegex(ValueError, "mesh"):
            assemble(f, coeffs(f))

"""Independent real-space variational test and optional VEQREC stage replay."""
import os
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from terpsichore.config import load_config
from terpsichore.reconstruct import (
    _force, _geometry, _grid, _half, _lambda_indices, _lamnew, _wall, reconstruct,
)


class TestReconstruction(unittest.TestCase):
    def test_geometry_preserves_input_handedness(self):
        # In-memory data can have individually contiguous channel planes.
        # Orienting Z and the Jacobian must not overwrite the caller's arrays.
        planes = np.zeros((7, 5, 2))
        planes[0, :, 0] = 4.
        planes[0, :, 1] = np.sqrt(np.arange(5)/4.)
        planes[1, :, 1] = -planes[0, :, 1]
        planes[2:5, 1:, 0] = 1.
        original = planes.copy()
        data = SimpleNamespace(modes=np.array([[0, 0], [1, 0]]),
                               coefficients=planes.transpose(1, 2, 0), inverse_period=1.)
        f = SimpleNamespace(pol=np.arange(8)*np.pi/4., tor=np.zeros(8), tpi=2*np.pi)
        _geometry(f, data)
        np.testing.assert_array_equal(planes, original)
        np.testing.assert_array_equal(f.fzv, -original[1])
        np.testing.assert_allclose(f.vjac, -1.)

    def test_regular_axis(self):
        m = np.array([0, 1, 2, 5])
        s = np.arange(7) / 6.
        a = np.array([1., .5, 3., -.25])
        nodes = a * s[:, None]**(m/2.)
        target = a * (.5*(s[1:] + s[:-1]))[:, None]**(m/2.)
        np.testing.assert_allclose(_half(nodes, m), target, rtol=1e-14, atol=1e-15)

    def test_lambda_self_conjugate_bins(self):
        for m, n in ((4, 0), (0, -3), (4, 3)):
            with self.subTest(m=m, n=n), self.assertRaisesRegex(ValueError, "aliases"):
                _lambda_indices(np.array([m]), np.array([n]), 8, 6)
        # A Nyquist component in just one coordinate need not be degenerate.
        _lambda_indices(np.array([4, 1]), np.array([-1, 3]), 8, 6)

    def test_lambda_against_direct_quadrature(self):
        # Direct Gram matrix with no FFT, sum/difference indices or Cholesky.
        m = np.array([0, 1, 1, 1, 2, 3])
        nfp, nj, nk = 3, 11, 8
        n = nfp * np.array([1, -1, 0, 1, -2, 2])
        u = np.tile(2*np.pi*np.arange(nj)/nj, nk)
        v = np.repeat(2*np.pi*np.arange(nk)/(nk*nfp), nj)
        cos = np.cos(u[:, None]*m - v[:, None]*n)
        d = np.stack([cos*m, -cos*n], axis=1)
        ft, fp = .21, .75
        pp, tp, tt = (-2. + .2*np.cos(u - 3*v),
                      .09*np.cos(3*v), -.3 + .04*np.cos(u + 3*v))
        metric = np.array([[pp, tp], [tp, tt]]).transpose(2, 0, 1)
        lhs = np.einsum("jai,jab,jbk->ik", d, metric, d)
        rhs = -np.einsum("jai,jab,b->i", d, metric, [ft, -fp])
        grid = np.array([pp, tp, tt]).reshape(3, nk, nj)
        indices = _lambda_indices(m, n//nfp, nj, nk)
        solution = _lamnew(grid, m, n, indices, ft, fp)
        np.testing.assert_allclose(solution, np.linalg.solve(lhs, rhs), atol=2e-15)
        np.testing.assert_allclose(lhs @ solution, rhs, atol=2e-13)
        with self.assertRaisesRegex(ValueError, "aliases"):
            _lambda_indices(m, n//nfp, 2, 2)

    def test_force_balance(self):
        s = np.arange(5) * .25
        sh = .5 * (s[1:] + s[:-1])
        f = SimpleNamespace(s=s, ni=4, vvp=np.full(4, 2.), ftp=np.full(5, .5),
                            fpp=np.ones(5), civ=2.*sh, cjv=-sh,
                            parpav=np.zeros(4), pth=1. - sh)
        _force(f)
        np.testing.assert_array_equal(f.pvp[:-1], -1.)
        np.testing.assert_array_equal(f.equiv[:-1], 0.)
        f.pth *= 2
        _force(f)
        np.testing.assert_allclose(f.equiv[:-1], 1./3.)

    def test_pseudo_vacuum(self):
        np.testing.assert_allclose(_grid(4, 0, 2., 0), np.arange(5)*.25)
        np.testing.assert_allclose(_grid(4, 2, 2., 0)[-2:], [1 + 2/np.e, 3])
        np.testing.assert_allclose(_grid(4, 2, 2., 2)[-2:], [1.5, 3])
        with self.assertRaisesRegex(ValueError, "degenerate"):
            _grid(4, 100, 2., 0)
        f = SimpleNamespace(ivac=2, nowall=1, npwall=0, gwall=10., drwal=.1,
                            dzwal=.5, ewall=1.2, awall=3., dwall=.3)
        _wall(f)
        np.testing.assert_allclose([f.rmxwal, f.rinwal], [13.4, 6.8])
        f.npwall = 3
        _wall(f)
        np.testing.assert_allclose([f.rmxwal, f.rinwal], [13.3, 6.7])
        np.testing.assert_array_equal(f.nwall[[3, 4, 5, 10]], [-3, 0, 3, 6])

    @unittest.skipUnless(os.environ.get("TERPS_VEQREC_DIR"), "optional VEQREC checkpoint")
    def test_veqrec(self):
        folder = Path(os.environ["TERPS_VEQREC_DIR"])
        cfg = load_config(os.environ.get("TERPS_CONFIG", folder / "config.toml"))
        f = reconstruct(folder / "fort.18", cfg)
        with (folder / "veqrec.bin").open("rb") as fp:
            for key in ("s ftp fpp civ cjv vvp aiota pth pvp pvpi equiv fvl r z "
                        "vjac vl vbp vbt vbsq").split():
                a = getattr(f, key)
                if key in ("ftp", "fpp", "pvp", "pvpi", "equiv"):
                    a = a[:-1]
                reference = np.fromfile(fp, "<f8", a.size).reshape(a.shape)
                deviation = np.max(np.abs(a - reference))
                print(key, "max_abs", deviation)
                with self.subTest(key=key):
                    # Finite differences and force normalization amplify cancellation.
                    tol = 2e-8 if key in ("pvp", "equiv") else 5e-11
                    np.testing.assert_allclose(a, reference, rtol=tol, atol=tol)
            self.assertFalse(fp.read(1))

"""Circular torus: all four continuations reduce to R=R0+s cosθ, Z=s sinθ."""
from types import SimpleNamespace
import unittest

import numpy as np

from terpsichore.vacuum import extend_vacuum


def torus(kind=1):
    ni, nj, nk, ivac, nper = 3, 16, 5, 2, 3
    njk = nj*nk
    pol = np.tile(np.arange(nj)*(2*np.pi/nj), nk)
    tor = np.repeat(np.arange(nk)*(2*np.pi/nk/nper), nj)
    mb, nb = np.array([0, 0, 1]), np.array([0, 3, 0])
    phase = mb[:, None]*pol - nb[:, None]*tor
    s = np.array([0., 1./3, 2./3, 1., 1.25, 2.])
    sh = (s[:ni] + s[1:ni+1]) / 2.
    f = SimpleNamespace(ni=ni, nj=nj, nk=nk, nper=nper, pol=pol, tor=tor, s=s,
                        dtdp=1./njk, mb=mb, nb=nb, tcos=np.cos(phase), tsin=np.sin(phase),
                        vp=np.ones(ni), ftp=np.array([1., 2., 3., 0.]),
                        fpp=np.array([0., .5, 1., 0.]))
    for grid, suffix in ((s[:ni+1], "i"), (sh, "")):
        z = np.zeros((len(grid), len(mb)))
        setattr(f, "fphv"+suffix, z.copy())
        z[:, 2] = grid
        setattr(f, "fz"+suffix, z.copy())
        z[:, 0] = 5.
        setattr(f, "fr"+suffix, z)
    for name in ("bjac", "gppl", "gtpl", "gttl", "gssu", "gstl", "gssl"):
        setattr(f, name, np.zeros((ni, njk)))
    f.mwall = np.zeros(13, dtype=int)
    f.nwall = np.zeros_like(f.mwall)
    f.frwall, f.fzwall = np.zeros(13), np.zeros(13)
    f.mwall[4] = 1
    f.frwall[0], f.frwall[4], f.fzwall[4] = 5., 2., 2.
    cfg = {"grid": {"ivac": ivac}, "physics": {"wct": 0.},
           "boundary": {"nowall": kind, "awall": 2., "dsvac": 1., "pvac": 2., "qvac": 2.}}
    return f, cfg


class TestVacuum(unittest.TestCase):
    def test_wall_periodicity(self):
        f, cfg = torus()
        f.nwall[1] = 1
        f.frwall[1] = .02
        with self.assertRaisesRegex(ValueError, "field periodicity"):
            extend_vacuum(f, cfg)
        f, cfg = torus()
        f.nwall[1] = 1  # inactive mode
        extend_vacuum(f, cfg)

    def test_all_wall_models(self):
        for kind in (-2, -1, 0, 1):
            with self.subTest(nowall=kind):
                f, cfg = torus(kind)
                extend_vacuum(f, cfg)
                self.assertEqual(f.ftp[-1], 3.5)
                self.assertEqual(f.fpp[-1], 1.25)
                np.testing.assert_allclose(f.rwall, 5 + 2*np.cos(f.pol), atol=1.e-13)
                np.testing.assert_allclose(f.zwall, 2*np.sin(f.pol), atol=1.e-13)
                np.testing.assert_allclose(f.vwall, f.tor, atol=1.e-13)
                np.testing.assert_array_equal(f.bjac[:f.ni], 0.)
                for i in range(f.ni, f.ni+2):
                    h = (f.s[i]+f.s[i+1])/2
                    r = 5 + h*np.cos(f.pol)
                    jac = -r*h
                    np.testing.assert_allclose(f.bjac[i], jac, atol=1.e-13)
                    np.testing.assert_allclose(f.vp[i], 5*h, atol=1.e-13)
                    np.testing.assert_allclose(f.gppl[i], r*r/jac, atol=1.e-13)
                    np.testing.assert_allclose(f.gttl[i], h*h/jac, atol=1.e-13)
                    np.testing.assert_allclose(f.gssl[i], 1/jac, atol=1.e-13)
                    for cross in (f.gssu, f.gstl, f.gtpl):
                        np.testing.assert_allclose(cross[i], 0., atol=1.e-13)

    def test_helical_shift_sign(self):
        f, cfg = torus(-1)
        f.fphvi[:, 1] = .05
        f.fphv[:, 1] = .05
        extend_vacuum(f, cfg)
        np.testing.assert_allclose(f.vwall, f.tor-.05*np.sin(3*f.tor))
        # phi = zeta - .05 sin(3 zeta); wall and PVI shifts match.
        h = (f.s[-2]+f.s[-1])/2
        jac = -(5+h*np.cos(f.pol))*h*(1.-.15*np.cos(3*f.tor))
        np.testing.assert_allclose(f.bjac[-1], jac)

    def test_bad_surface_and_fixed_boundary(self):
        f, cfg = torus()
        f.fzi *= -1.
        f.fz *= -1.
        with self.assertRaisesRegex(ValueError, "intersecting"):
            extend_vacuum(f, cfg)
        f, cfg = torus(-2)
        cfg["boundary"]["awall"] = 9.
        with self.assertRaisesRegex(ValueError, "major axis"):
            extend_vacuum(f, cfg)
        fixed = SimpleNamespace()
        self.assertIs(extend_vacuum(fixed, {"grid": {"ivac": 0}}), fixed)

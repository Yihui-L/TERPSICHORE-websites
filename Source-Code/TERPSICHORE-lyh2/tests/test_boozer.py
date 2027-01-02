"""Manufactured VMTOBO, pressure, MDE, and MERCIE checks independent of Fortran."""
from types import SimpleNamespace
import importlib.util
import unittest
from unittest.mock import patch

import numpy as np

from terpsichore.boozer import _currents, _extint, _mercier, _project_cpu, map_equilibrium


def _state(lpress=2):
    ni, nj, nk = 6, 16, 8
    t = np.tile(np.arange(nj)*2*np.pi/nj, nk)
    p = np.repeat(np.arange(nk)*2*np.pi/nk, nj)
    m, n = np.array([0, 0, 1, 1]), np.array([0, 1, -1, 0])
    angle = m[:, None]*t - n[:, None]*p
    s = np.linspace(0., 1., ni+1)
    sh = .5*(s[1:] + s[:-1])
    rho = np.sqrt(sh[:, None])
    ones = np.ones((ni, nk*nj))
    zeros = np.zeros_like(ones)
    # Identity angle mapping: constant covariant fields, Jacobian -1.
    # Includes a signed n=-1, m=1 component and a helical-axis term.
    f = SimpleNamespace(
        ni=ni, njk=nj*nk, ivac=0, s=s, pol=t, tor=p, dtdp=1/(nj*nk),
        mb=m, nb=n, lmnb0=0, tcos=np.cos(angle), tsin=np.sin(angle),
        fpp=np.r_[.3 + .1*sh, 0.], ftp=np.r_[np.ones(ni), 0.],
        civ=np.ones(ni), cjv=np.zeros(ni), pth=2*(1.-sh),
        vbp=-ones, vbt=zeros, vl=zeros, vjac=-ones, vbsq=ones,
        sigmav=ones, tauv=ones, parpv=zeros, perpv=zeros,
        fvl=np.zeros((ni, 3)),
        r=4 + rho*np.cos(t) + .05*rho*np.cos(t+p) + .1*np.cos(p),
        z=rho*np.sin(t),
    )
    config = {"physics": {"lcurrf": 2, "lpress": lpress, "deltajp": .04, "curfac": 1.},
              "output": {"rplmin": 0.2}}
    return f, config


class TestBoozer(unittest.TestCase):
    def test_nonuniform_cpu_projection(self):
        rng = np.random.default_rng(812)
        theta, phi = rng.uniform(-1., 6., size=(2, 2, 263))
        channels = rng.normal(size=(len(theta), 10, theta.shape[1]))
        # Unequal sparse tables and a nearly full spectrum. Shuffle the
        # constant away from the first slot and force a short angular tail.
        dense = [(m, 3*n) for m in (0, 1, 3, 32) for n in (-8, -1, 0, 1, 8)
                 if (m or n >= 0) and (m, n) != (3, 1)]
        sparse = [(0, 0), (1, -3), (2, 6), (3, -9)]
        for pairs in (dense, sparse):
            m, n = rng.permutation(pairs).T
            factors = np.where((m == 0) & (n == 0), 1., 2.)/theta.shape[1]
            phase = m[:, None]*theta[:, None] - n[:, None]*phi[:, None]
            ref = np.cos(phase) @ channels[:, :9].transpose(0, 2, 1)
            z = (np.sin(phase)*channels[:, 9:10]).sum(axis=2)
            with self.subTest(modes=len(m)), patch("terpsichore.boozer._PHASE_ENTRIES", 512):
                even, odd = _project_cpu(theta, phi, m, n, factors, channels.__getitem__)
                np.testing.assert_allclose(even, ref*factors[:, None], atol=2e-14, rtol=1e-13)
                np.testing.assert_allclose(odd, z*factors, atol=2e-14, rtol=1e-13)

    @unittest.skipUnless(importlib.util.find_spec("warp"), "requires warp-lang")
    def test_warp_mapping(self):
        import warp as wp
        from terpsichore.warp_mapping import project
        wp.init()
        devices = ["warp-cpu"] + (["cuda"] if wp.is_cuda_available() else [])
        # Nonuniform angles, nonzero hot channels, tail shorter than a block.
        rng = np.random.default_rng(7153)
        theta, phi = rng.normal(size=(2, 3, 263))
        m, n = np.array([0, 1, 0, 32]), np.array([0, -3, 6, 27])
        factors = np.array([1., 2., 2., 2.])/theta.shape[1]
        channels = rng.normal(size=(len(theta), 10, theta.shape[1]))
        phase = m[:, None]*theta[:, None] - n[:, None]*phi[:, None]
        expected = np.cos(phase) @ channels.transpose(0, 2, 1)
        expected[:, :, 9] = (np.sin(phase) * channels[:, 9:10]).sum(axis=2)
        expected *= factors[None, :, None]
        ref = map_equilibrium(*_state())
        for device in devices:
            with self.subTest(device=device):
                got = project(theta, phi, m, n, factors, channels, device)
                np.testing.assert_allclose(got, expected, atol=3e-14, rtol=1e-13)
                f, c = _state()
                c["runtime"] = {"device": device}
                map_equilibrium(f, c)
                self.assertEqual(f.mapping_device, device)
                for field in ("fr", "fz", "fphv", "fbsq", "bjac", "sigbs", "gssl"):
                    np.testing.assert_allclose(getattr(f, field), getattr(ref, field),
                                               atol=5.e-13, rtol=5.e-13)

    def test_identity_mapping_and_metric(self):
        f, c = _state()
        r, z = f.r.copy(), f.z.copy()
        map_equilibrium(f, c)
        np.testing.assert_allclose(f.r, r, atol=1.e-13)
        np.testing.assert_allclose(f.z, z, atol=1.e-13)
        np.testing.assert_allclose(f.angular_weight_mean, 1.)
        np.testing.assert_allclose(f.fr[:, 1], .1)
        np.testing.assert_allclose(f.fr[:, 2], .05*np.sqrt(.5*(f.s[1:]+f.s[:-1])))
        np.testing.assert_array_equal(f.active_boozer, [True, False, False, True])
        np.testing.assert_allclose(f.fri[:-1, 3], np.sqrt(f.s[:-1]), atol=1e-14)
        np.testing.assert_allclose(f.fri[-1, 3], 1.5*f.fr[-1, 3] - .5*f.fr[-2, 3])
        np.testing.assert_allclose(f.fphv, 0., atol=1.e-13)
        np.testing.assert_allclose(f.bjac, -1.)
        np.testing.assert_allclose(f.gssu, -f.gttl, atol=1.e-14)
        np.testing.assert_allclose(f.vp, 1.)
        np.testing.assert_allclose(f.pp, -2.)
        np.testing.assert_allclose(f.fppp, .1)
        np.testing.assert_allclose(f.ftpp, 0.)
        np.testing.assert_allclose(f.bjacs, 0., atol=1.e-13)
        self.assertEqual(f.glm.shape, (f.ni, 4))
        np.testing.assert_array_equal(f.glm_valid, np.isfinite(f.glm))

    def test_reconstructed_pressure_skip_and_singular(self):
        f, c = _state(-9)
        c["physics"]["lcurrf"] = 1
        map_equilibrium(f, c)
        np.testing.assert_allclose(f.pp, 0., atol=1.e-13)
        np.testing.assert_allclose(f.ci, 1.)
        np.testing.assert_allclose(f.cj, 0., atol=1.e-13)
        self.assertIsNone(f.glm)
        f, c = _state()
        f.ftp[1] = 0.
        with self.assertRaisesRegex(ValueError, "singular"):
            map_equilibrium(f, c)

    def test_boozer_threshold_is_only_diagnostic(self):
        f, c = _state()
        map_equilibrium(f, c)
        f.fr[:, 2] = f.fz[:, 2] = f.fphv[:, 2] = 0.
        _extint(f, 1.e-99)
        self.assertFalse(f.active_boozer[2])
        geometry = f.ri.copy()
        _extint(f, 0.)
        self.assertTrue(f.active_boozer[2])
        np.testing.assert_array_equal(f.ri, geometry)

    def test_signed_mde_and_zero_harmonic(self):
        f, c = _state()
        map_equilibrium(f, c)
        f.fbjac[:, 1:] = 0.
        f.fbjac[:, 2] = .3
        f.cjp[:] = .7
        phase = _currents(f, c["physics"])
        p = phase[:, 2]
        np.testing.assert_allclose(p, f.fpp[:f.ni]+1.)
        amplitude = -.6*p / (p*p + .04*(p + f.fpp[:f.ni])**2)
        expected = amplitude[:, None]*f.tsin[2]
        expected[0] = 2*expected[1] - expected[2]
        np.testing.assert_allclose(f.sigbs, expected, atol=1e-13)
        before = f.parkur.copy()
        c["physics"]["curfac"] = 2.
        _currents(f, c["physics"])
        np.testing.assert_array_equal(f.parkur, before)
        np.testing.assert_allclose(f.parjp - before, .7)
        c["physics"]["lcurrf"] = 9
        _currents(f, c["physics"])
        np.testing.assert_allclose(f.parjp, f.parkur/f.sigmab)
        expected = f.sigmab * (f.fpp[:f.ni,None]*f.gstl + f.ftp[:f.ni,None]*f.gspl)
        np.testing.assert_allclose(f.sigbs[1:], expected[1:])

    def test_mercier_limit_and_shear_mask(self):
        f, c = _state()
        map_equilibrium(f, c)
        # j=-1, sigma=tau=1; fpp=.5, fppp=.5, ftp=1, det=-1,
        # t0=-1, t1=-1; zero pressure, current alternating ±1.
        f.fpp[:] = f.fppp[:] = .5
        f.pp[:] = f.cjp[:] = f.cip[:] = 0.
        f.gssu[:] = 1.
        f.sigmab[:] = f.taub[:] = 1.
        f.parkur[:] = f.parjp[:] = np.tile([-1., 1.], f.njk//2)
        phase = f.mb*f.fpp[:-1,None] - f.nb*f.ftp[:-1,None]
        _mercier(f, phase)
        # hq=-1, dper=dsec=hdsc=0, hdsq=-4; h=4.
        np.testing.assert_allclose(f.glm, np.tile([-3.75, .75, -3.75, .75], (f.ni, 1)))
        # A surface-constant current cancels from both criteria, even when
        # the uncentered second moment would lose all significant digits.
        f.parkur[:] = f.parjp[:] = 1.e9 + np.tile([-1., 1.], f.njk//2)
        _mercier(f, phase)
        np.testing.assert_allclose(f.glm, np.tile([-3.75, .75, -3.75, .75], (f.ni, 1)))
        f.gssu[:] = np.tile([1., .5], f.njk//2)  # w=(1,2), d=-1, h=8
        _mercier(f, phase)
        np.testing.assert_allclose(f.glm, np.tile([-6.75, .75, -6.75, .75], (f.ni, 1)))
        f.parkur[:] = f.parjp[:] = 1.e9
        _mercier(f, phase)
        np.testing.assert_allclose(f.glm[:, ::2], .25)
        self.assertFalse(f.glm_valid[:, 1::2].any())
        f.fppp[:] = 0.
        _mercier(f, phase)
        self.assertFalse(f.mercier_valid.any())
        self.assertTrue(np.isnan(f.glm).all())

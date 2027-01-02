"""Mixed-grid contract tests; optional independent reference and DESC replays."""
import json
import math
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from terpsichore.equilibrium import load_equilibrium, prepare_equilibrium, read_legacy


def _fixture(path):
    """Small asymmetric-in-n spectrum with *stellarator-symmetric* coefficients."""
    with Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as f:
        for name, count in (("radius", 5), ("ordinary", 3), ("nyquist", 4)):
            f.createDimension(name, count)
        scalars = dict(nfp=3, ns=5, mpol=2, ntor=1, mnmax=3, mnmax_nyq=4,
                       lasym__logical__=0, ier_flag=0, gamma=0., wb=.05,
                       volume_p=4 * math.pi**2 * 2.5)
        for name, value in scalars.items():
            f.createVariable(name, "f8" if isinstance(value, float) else "i4")[...] = value
        for name, values in dict(xm=[1, 0, 1], xn=[0, 0, -3],
                                 xm_nyq=[0, 1, 1, 1], xn_nyq=[0, -3, 0, 3]).items():
            dim = "nyquist" if name.endswith("nyq") else "ordinary"
            f.createVariable(name, "f8", (dim,))[:] = values
        for name, values in dict(iotas=[0, .3, .4, .5, .6], mass=[0, 5, 4, 3, 2],
                                 pres=[0, 100., 50., 25., 10.], phips=[0, -1, -1, -1, -1],
                                 vp=[0, 1, 2, 3, 4]).items():
            f.createVariable(name, "f8", ("radius",))[:] = values
        s = np.arange(5.)
        for name, cols in dict(rmnc=[s, 8.+s, .1*s], zmns=[2*s, 0*s, -.1*s],
                               gmnc=[-s, .25*s, 1e-105*s, -.25*s]).items():
            dim = "nyquist" if name == "gmnc" else "ordinary"
            f.createVariable(name, "f8", ("radius", dim))[:] = np.column_stack(cols)


class TestEquilibrium(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.vmec = self.root / "wout.nc"
        self.output = self.root / "fort.18"
        self.options = {"format": "vmec", "path": str(self.vmec)}
        _fixture(self.vmec)

    def test_signed_modes_mixed_grids_and_units(self):
        result = prepare_equilibrium(self.options, self.output)
        json.dumps(result, allow_nan=False)
        self.assertEqual((result["nfp"], result["ns"], result["mnmax"]), (3, 5, 4))
        self.assertEqual(result["missing_counters"], ["itfsq", "niter"])
        self.assertAlmostEqual(result["volume"], 10 * math.pi**2)
        lines = self.output.read_text().splitlines()
        self.assertEqual((len(lines), len(lines[0])), (46, 93))
        self.assertEqual([int(lines[0][k:k+4]) for k in range(60, 92, 4)],
                         [4, 5, 2, 1, 3, 1, 0, 0])
        self.assertEqual(list(map(float, lines[2].split())), [1, 1, 0, 0])
        self.assertEqual(list(map(float, lines[4].split())), [0, 0, 0, 0])
        self.assertEqual(list(map(float, lines[11].split())), [1, -3, .1, -.1, .25])
        self.assertEqual(list(map(float, lines[15].split())), [1, 3, 0, 0, -.25])
        self.assertIn("1.00000000000000-105", lines[13])
        self.assertEqual([float(lines[1+8*i].split()[-1]) for i in range(5)],
                         [0, -1, -2, -3, -4])
        profile = np.array([list(map(float, row.split())) for row in lines[-5:]])
        np.testing.assert_array_equal(profile[0], 0.)
        np.testing.assert_allclose(profile[1], [.3, 5, 4*math.pi*1e-5, 1, 1], rtol=1e-14)
        np.testing.assert_array_equal(profile[:, 4], [0, 1, 2, 3, 4])

    def test_invalid_wout_preserves_prior_target(self):
        self.output.write_bytes(b"prior")
        for key, idx, value in [
            ("lasym__logical__", (), 1), ("ier_flag", (), 1), ("ns", (), 998),
            ("xm", 2, 1.5), ("xn", 2, 1), ("xn_nyq", 3, -3), ("xn", 2, 6),
            ("xm_nyq", 2, 37), ("xn_nyq", 3, 93), ("gmnc", (1, 0), 2.),
            ("volume_p", (), .2), ("iotas", 0, .2), ("phips", 2, 0.),
            ("rmnc", (1, 2), np.nan), ("zmns", (4, 0), 0.),
        ]:
            with self.subTest(key=key, idx=idx):
                _fixture(self.vmec)
                with Dataset(self.vmec, "a") as f:
                    f.variables[key][idx] = value
                with self.assertRaises(ValueError):
                    prepare_equilibrium(self.options, self.output)
                with self.assertRaises(ValueError):
                    load_equilibrium(self.options, self.root)
                self.assertEqual(self.output.read_bytes(), b"prior")

    def test_matching_lengths_do_not_prove_axes_match(self):
        self.output.write_bytes(b"prior")
        for name in ("xn", "xn_nyq", "pres", "mass", "iotas", "phips"):
            with self.subTest(name=name):
                _fixture(self.vmec)
                with Dataset(self.vmec, "a") as f:
                    values = f[name][:]
                    f.createDimension("unrelated", len(values))
                    f.renameVariable(name, "original")
                    f.createVariable(name, "f8", ("unrelated",))[:] = values
                with self.assertRaisesRegex(ValueError, "must share"):
                    load_equilibrium(self.options, self.root)
                with self.assertRaisesRegex(ValueError, "must share"):
                    prepare_equilibrium(self.options, self.output)
                self.assertEqual(self.output.read_bytes(), b"prior")

    def test_signgs_matches_signed_angular_mean(self):
        with Dataset(self.vmec, "a") as f:
            f.createVariable("signgs", "i4")[...] = -1
        load_equilibrium(self.options, self.root)
        for sign in (0, 1):
            with Dataset(self.vmec, "a") as f:
                f["signgs"][...] = sign
            with self.assertRaisesRegex(ValueError, "signgs"):
                load_equilibrium(self.options, self.root)
            with self.assertRaisesRegex(ValueError, "signgs"):
                prepare_equilibrium(self.options, self.output)
        self.assertFalse(self.output.exists())
        # signgs is not required to be negative in NetCDF. Preserve the sign.
        with Dataset(self.vmec, "a") as f:
            f["gmnc"][:] = -f["gmnc"][:]
            f["zmns"][:] = -f["zmns"][:]
        data = load_equilibrium(self.options, self.root)
        np.testing.assert_array_equal(data.coefficients[:, 0, 2], np.arange(5.))

    def test_minimum_surfaces_matches_solver(self):
        prepare_equilibrium(self.options, self.output)
        raw = self.output.read_bytes()
        self.output.write_bytes(raw[:64] + b"   4" + raw[68:])
        with self.assertRaisesRegex(ValueError, "invalid fort.18 dimensions"):
            read_legacy(self.output)
        with Dataset(self.vmec, "a") as f:
            f["ns"][...] = 4
        with self.assertRaisesRegex(ValueError, "unsupported wout dimensions"):
            load_equilibrium(self.options, self.root)

    def test_memory_path_retains_double_precision(self):
        # A value that cannot round-trip through a legacy 1PE22.14 field.
        exact = np.nextafter(12., 13.)
        with Dataset(self.vmec, "a") as f:
            f.createVariable("version_", "f8")[...] = 9.0
            f["rmnc"][-1, 1] = exact
        direct = load_equilibrium(self.options, self.root)
        self.assertFalse(self.output.exists())
        self.assertEqual(direct.coefficients[-1, 0, 0], exact)
        self.assertEqual(direct.inverse_period, 1. / 3.)
        self.assertEqual(direct.info["transfer"], "memory")
        self.assertEqual(direct.info["wout_version"], 9.0)
        self.assertNotIn("sha256", direct.info)
        prepare_equilibrium(self.options, self.output)
        legacy = read_legacy(self.output)
        self.assertNotEqual(legacy.coefficients[-1, 0, 0], exact)
        np.testing.assert_array_equal(direct.modes, legacy.modes)
        for name in ("coefficients", "profiles"):
            np.testing.assert_allclose(getattr(direct, name), getattr(legacy, name),
                                       rtol=1e-14, atol=0.)

    def test_old_field_limit_is_not_a_python_input_limit(self):
        with Dataset(self.vmec, "a") as f:
            f.createVariable("niter", "i4")[...] = 10001
        info = load_equilibrium(self.options, self.root).info
        self.assertEqual(info["ns"], 5)
        self.assertIsNone(info["wout_version"])
        with self.assertRaisesRegex(ValueError, "I4 header"):
            prepare_equilibrium(self.options, self.output)
        self.assertFalse(self.output.exists())

    def test_fort18_passthrough_and_corruption(self):
        original = prepare_equilibrium(self.options, self.output)
        copy = self.root / "copy"
        raw = self.output.read_bytes()
        options = dict(format="fort18", path=self.output)
        self.assertEqual(prepare_equilibrium(options, copy)["sha256"], original["sha256"])
        self.assertEqual(copy.read_bytes(), raw)
        for damaged in (raw[:-20], raw + b"\n", raw.replace(b"0.00000000000000E+00",
                                                          b"9.00000000000000E+00", 1)):
            self.output.write_bytes(damaged)
            with self.assertRaises(ValueError):
                prepare_equilibrium(options, copy)
            self.assertEqual(copy.read_bytes(), raw)

    @unittest.skipUnless(os.environ.get("TERPS_NCSX_DIR"), "optional NCSX fixture")
    def test_ncsx_reference(self):
        folder = Path(os.environ["TERPS_NCSX_DIR"])
        prepare_equilibrium(dict(format="vmec", path=folder / "wout_ncsx_c09r00_fixed.nc"),
                            self.output)
        self.assertEqual(self.output.read_bytes(), (folder / "fort.18").read_bytes())
        native = load_equilibrium(dict(format="vmec", path=folder / "wout_ncsx_c09r00_fixed.nc"),
                                  self.root)
        old = read_legacy(folder / "fort.18")
        np.testing.assert_array_equal(native.modes, old.modes)
        np.testing.assert_allclose(native.coefficients, old.coefficients, rtol=1e-14, atol=0.)
        np.testing.assert_allclose(native.profiles, old.profiles, rtol=1e-14, atol=0.)

    @unittest.skipUnless(os.environ.get("TERPS_DESC_H5"), "optional trusted DESC HDF5")
    def test_desc_roundtrip(self):
        result = prepare_equilibrium(dict(format="desc", path=os.environ["TERPS_DESC_H5"]),
                                     self.output)
        vmec = self.root / "desc_wout.nc"
        second = prepare_equilibrium(dict(format="vmec", path=vmec), self.root / "second")
        self.assertEqual(result["sha256"], second["sha256"])
        self.assertEqual(result["wout_sha256"], second["source_sha256"])

    def test_internal_desc_export_cleanup(self):
        from shutil import copyfile
        def export(source, target, settings):
            copyfile(self.vmec, target)
            return dict(theta_shift_pi=False)
        with patch("terpsichore.equilibrium._isolated_desc", export):
            data = load_equilibrium(dict(format="desc", path=self.vmec), self.root)
        self.assertEqual(data.info["transfer"], "memory")
        self.assertEqual(list(self.root.iterdir()), [self.vmec])

    def test_wrong_formatted_version(self):
        text = self.root/"wout.txt"
        text.write_text("VMEC VERSION = 9.2\n")
        with self.assertRaisesRegex(ValueError, "8.52"):
            load_equilibrium(dict(format="vmec852", path=text), self.root)

    @unittest.skipUnless(os.environ.get("TERPS_QAS3_DIR"), "optional formatted QAS3 equilibrium")
    def test_qas3_vmec852(self):
        folder = Path(os.environ["TERPS_QAS3_DIR"])
        options = dict(format="vmec852", path=folder/"wout_QAS3_fx_cur75_bench.txt")
        direct = load_equilibrium(options, self.root)
        ref = read_legacy(folder/"fort.18")
        self.assertFalse(self.output.exists())
        np.testing.assert_array_equal(direct.modes, ref.modes)
        for name in ("coefficients", "profiles"):
            np.testing.assert_allclose(getattr(direct, name), getattr(ref, name), rtol=1e-14, atol=0.)
        prepare_equilibrium(options, self.output)
        self.assertEqual(self.output.read_bytes(), (folder/"fort.18").read_bytes())

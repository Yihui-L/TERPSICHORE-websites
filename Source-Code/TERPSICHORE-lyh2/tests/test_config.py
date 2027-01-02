"""Control tables and file contract, independent of compiled solvers."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import unittest
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from terpsichore.config import (
    PARAMETERS, display_mask, import_input, load_config, mode_counts, read_input,
    validate_equilibrium, validate_fort18, validate_modes, write_input, write_toml,
)

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
# Canonical JSON digests of the physical input fields, including inactive
# columns and sign of zero. Obtained from the published 1.2 controls, not
# from the generated case TOML or its round-trip.
CASES = {
    "ncsx": (1073, 325, 6288, 871, "57d148ac75893cfc537cee448803e2ce6d0baa1254e479e04538a2a07b0a465c"),
    "qas3": (305, 191, 1752, 553, "df19629df21d9e8527ec439e6aaaf54e6a005c94d1c26a7da7c7288ade61f40b"),
}


def _control(cfg):
    return {k: v for k, v in cfg.items() if k not in ("equilibrium", "runtime")}


class TestConfig(unittest.TestCase):
    def setUp(self):
        self.cfg = load_config(EXAMPLES / "qas3.toml")
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "control"

    def test_controls(self):
        for name, (lmnb, lmns, lssl, lssd, digest) in CASES.items():
            with self.subTest(name=name):
                c = load_config(EXAMPLES / f"{name}.toml")
                self.assertEqual(mode_counts(c), dict(lmnb=lmnb, lmns=lmns, lssl=lssl, lssd=lssd))
                content = json.dumps(_control(c), sort_keys=True, separators=(",", ":"))
                self.assertEqual(sha256(content.encode()).hexdigest(), digest)
                self.assertEqual(Path(c["equilibrium"]["path"]).parent, EXAMPLES)
                write_input(c, self.path)
                self.assertEqual(_control(c), _control(read_input(self.path)))
                toml = self.path.with_suffix(".toml")
                import_input(self.path, toml, format="desc", equilibrium_path="eq.h5")
                converted = load_config(toml)
                self.assertEqual(_control(converted), _control(c))
                self.assertEqual(converted["equilibrium"]["path"], str((toml.parent / "eq.h5").resolve()))

    def test_raw_layout_and_stored_inactive_columns(self):
        write_input(self.cfg, self.path)
        lines = self.path.read_text().splitlines()
        self.assertEqual(lines[0][15:23], "QAS3_n1")
        self.assertEqual(lines[12][5:79:2], " " * 37)
        self.assertEqual(lines[12][6:79:2], "0" + "1"*36)
        self.assertEqual(lines[12][79:], "-10")
        self.assertEqual(int(lines[46][77:79]), 1)
        self.assertEqual(float(lines[49][24:36]), -1.5)
        self.assertEqual(int(lines[54][71:77]), 0)
        self.assertEqual(int(lines[56][71:77]), 3)
        self.assertEqual(lines[61][117:], "-14")
        self.assertEqual(float(lines[92][14:26]), -6e-5)
        self.assertEqual(float(lines[92][26:38]), 1e-4)
        self.path.write_text("\n".join(lines[:6] + lines[9:]))
        with self.assertRaises(ValueError):
            read_input(self.path)

    def test_unsupported_and_nonfinite(self):
        for section, key, value in (
            ("spectrum", "mm", 37), ("spectrum", "nmin", -31), ("spectrum", "nsta", 0),
            ("spectrum", "boozer", ["0"*37]), ("spectrum", "displacement", ["0"*56]*29),
            ("spectrum", "mpinit", 120), ("runtime", "device", "cuda_or_cpu"),
            ("grid", "mmaxdf", 109), ("grid", "nmaxdf", 19), ("grid", "lssl", 1751),
            ("grid", "lssd", 552), ("physics", "modelk", True), ("physics", "qonax", 0),
            ("physics", "qonax", float("nan")), ("grid", "insol", 1), ("boundary", "igreen", 1),
            ("runtime", "postprocess", 1), ("runtime", "eigenpairs", 9),
            ("runtime", "residual_tolerance", float("inf")), ("iteration", "nev", 2),
            ("iteration", "nitmax", 1), ("iteration", "epspam", 0.0),
            ("runtime", "unrecognized", 1), ("equilibrium", "surfaces", 128),
            ("case", "title", "too many chars"), ("boundary", "qvac", 1.0),
            ("physics", "curfac", 1.123456789), ("boundary", "npwall", 100),
        ):
            with self.subTest(section=section, key=key, value=value):
                c = deepcopy(self.cfg)
                c[section][key] = value
                with self.assertRaises(ValueError):
                    write_input(c, self.path)
                self.assertFalse(self.path.exists())

    def test_displacement_collocation(self):
        cfg = self.cfg
        cfg["grid"].update(nj=32, nk=24)
        spec = cfg["spectrum"]

        def check(modes, offset=0):
            rows = [["0"] * 56 for _ in range(73)]
            for m, n in modes:
                rows[36+n][m] = "1"
            spec.update(mms=55, nsmin=-36, nsmax=36, mpinit=offset,
                        displacement=["".join(row) for row in rows])
            write_toml(cfg, self.path)

        # NK=24 per field period, so rows differing by 24 are distinct at
        # NSTA=3. Neither these nor the folded sum of two m's is an alias.
        check([(16, 1), (16, 25), (1, 36)])
        for par in (0., .5, 1.e-10):
            cfg["physics"]["parfac"] = par
            for modes in ([(16, 0)], [(0, 36)], [(3, -36), (3, 36)],
                          [(1, 1), (33, 1)], [(1, 1), (31, -1)]):
                with self.subTest(par=par, modes=modes), self.assertRaisesRegex(ValueError, "aliases"):
                    check(modes)
            with self.assertRaisesRegex(ValueError, "null component"):
                check([(0, 0)])
            with self.assertRaisesRegex(ValueError, "aliases"):
                check([(1, 0)], offset=15)
        cfg["physics"]["parfac"] = .25
        check([(1, 1), (31, -1)])
        with self.assertRaisesRegex(ValueError, "null component"):
            check([(0, 0)])  # a vacuum cell cannot support a uniform eta
        cfg["grid"]["ivac"] = 0
        check([(0, 0)])
        cfg["physics"]["parfac"] = 1.e-10  # cos(2π*parfac) rounds to exactly 1.
        with self.assertRaisesRegex(ValueError, "null component"):
            check([(0, 0)])

    def test_default_runtime_and_fixed_boundary(self):
        c = deepcopy(self.cfg)
        del c["runtime"]
        c["grid"]["ivac"] = 0
        c["boundary"]["pvac"] = 0.5
        write_toml(c, self.path)
        restored = load_config(self.path)
        self.assertEqual(restored["runtime"], self.cfg["runtime"])
        self.assertEqual(len(PARAMETERS), len({x["name"] for x in PARAMETERS}))
        self.assertEqual({x["name"] for x in PARAMETERS},
                         {f"{g}.{k}" for g, options in restored.items() for k in options})
        del c["physics"]["lpress"]
        with self.assertRaisesRegex(ValueError, "missing physics.lpress"):
            write_toml(c, self.path)

    def test_display_mask(self):
        import numpy as np
        # One plasma and one vacuum cell; X0,Y1,X1,Y2,X2.
        p = SimpleNamespace(ni=1, xi=lambda z: z[::2], eta=lambda z: z[1::2])
        v = np.zeros((5, 3))
        v[2, 0], v[1, 1], v[3, 2] = -3., 4., 12.
        opt = self.cfg["output"]
        opt.update(lefcpl=1, xplo=3./13.)
        for z in (v, -2*v):
            np.testing.assert_array_equal(display_mask(self.cfg, p, z), [False, True, False])
        opt.update(xplo=.2)
        np.testing.assert_array_equal(display_mask(self.cfg, p, v), [True, True, False])
        opt.update(lefcpl=0)
        self.assertFalse(display_mask(self.cfg, p, v).any())
        with self.assertRaises(ValueError):
            display_mask(self.cfg, p, 0*v)

    def test_equilibrium_periods_capacity_and_sign(self):
        validate_equilibrium(self.cfg, 3, 65, 94)
        for args in ((4, 65, 94), (3, 998, 94), (3, 65, 305)):
            with self.assertRaises(ValueError):
                validate_equilibrium(self.cfg, *args)
        # Tiny generated first surface. Preserve sign; xn is not a row index.
        head = " "*36 + f"{1/3:12.5E}" + " "*12 + f"{3:4d}{65:4d}"
        def record(m, xn):
            return f" {m:22.14E}{xn:22.14E}\nsecond line\n"
        start = head + "\n" + record(0, 0) + record(0, 3)
        self.path.write_text(start + record(1, -30))
        validate_fort18(self.cfg, self.path)
        for bad in [(0, -3), (1, -33), (1, -29), (0, 3)]:
            self.path.write_text(start + record(*bad))
            with self.assertRaises(ValueError):
                validate_fort18(self.cfg, self.path)

    def test_native_and_python_grid_contract(self):
        cfg = deepcopy(self.cfg)
        cfg["grid"]["nj"] = 2
        with self.assertRaisesRegex(ValueError, "lambda spectrum aliases"):
            validate_modes(cfg, 3, 65, [(0, 0)])
        cfg = deepcopy(self.cfg)
        cfg["boundary"]["npwall"] = 2
        with self.assertRaisesRegex(ValueError, "wall harmonics"):
            validate_modes(cfg, 3, 65, [(0, 0)])
        cfg["boundary"].update(dwall=0, drwal=0, dzwal=0, ewall=1)
        validate_modes(cfg, 3, 65, [(0, 0)])

    def test_runtime_overrides(self):
        for opts in (dict(threads=True), dict(solver="typo"), dict(device="gpu"),
                     dict(device="cuda", solver="reference")):
            with self.assertRaises(ValueError):
                load_config(EXAMPLES/"qas3.toml", **opts)
        self.cfg["runtime"]["eigenpairs"] = 2
        write_toml(self.cfg, self.path)
        with self.assertRaisesRegex(ValueError, "one eigenpair"):
            load_config(self.path, solver="reference")

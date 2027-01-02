"""Manufactured hybrid cells, and optional checks against a PAMERA capture."""
import os
from pathlib import Path
import struct
import unittest

import numpy as np

from terpsichore.matrix import Blocks, load_matrix, write_vector


def _synthetic_file(path, vacuum, corrupt=False):
    """Independent tiny binary fixture with nonsymmetric off-diagonal blocks."""
    ni, m = 3, 2
    n = ni + vacuum
    x = np.eye(m)
    y = np.array([[3., 2.], [2., 5.]])
    b = np.tile(2 * y, (n+1, 1, 1))
    b[0], b[-1] = 2*x, 4*x
    d = np.tile(4 * x, (n, 1, 1))
    a = np.array([[1., 2.], [3., -1.]])
    c = np.tile(a, (n, 1, 1))
    e, g = 2*c, 3*c
    c[0] = c[-1] = e[0] = g[-1] = 0.
    bk = np.tile(x, (n+1, 1, 1))
    bk[0], bk[-1], bk[ni+1:] = 0., 0., 0.
    dk = d.copy()
    dk[ni:] = 0.
    z = np.zeros_like(c)
    if corrupt:
        b[1, 1, 0] += 1.
    with path.open("wb") as stream:
        stream.write(struct.pack("<8s4i2d", b"TERPSWK2", ni, n, m, 1, -.01, 100.))
        stream.write(struct.pack("<4i", 1, 3, -1, 4))
        for a in ([.5, 0.], np.arange(n+1) / ni, [.4, .5, .6], [1., .5, 0.],
                  b, e, c, d, g, bk, z, z, dk, z):
            np.asarray(a, dtype="<f8").tofile(stream)
        for i in range(n):
            stream.write(struct.pack("<6d", 3., 2., 5., 3., 2., 5.))


class TestMatrix(unittest.TestCase):
    def test_sparse_and_cell_action(self):
        rng = np.random.default_rng(142)
        for n, m in [(1, 1), (5, 3), (6, 8)]:
            b = rng.normal(size=(n+1, m, m))
            d, e, c, g = rng.normal(size=(4, n, m, m))
            w = Blocks(b + b.swapaxes(1, 2), e, c, d + d.swapaxes(1, 2), g)
            vector = rng.normal(size=w.size)
            dense = w.as_bsr().toarray()
            np.testing.assert_array_equal(dense, dense.T)
            np.testing.assert_allclose(w.matvec(vector), dense @ vector, atol=2.e-14)
            np.testing.assert_array_equal(dense[:m, m:2*m], e[0])
            np.testing.assert_array_equal(dense[:m, 2*m:3*m], c[0])
            np.testing.assert_array_equal(dense[m:2*m, 2*m:3*m], g[0])

    def test_bad_shape(self):
        a = np.ones((2, 2, 2))
        with self.assertRaises(ValueError):
            Blocks(a, a, a, a, a)

    def test_pencil_and_energy(self):
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as d:
            path = Path(d) / "test.bin"
            for vac in (0, 2):
                _synthetic_file(path, vac)
                p = load_matrix(path)
                np.testing.assert_array_equal(p.m, [1, 3])
                np.testing.assert_array_equal(p.n, [-1, 4])
                self.assertEqual(p.M, 2)
                self.assertEqual(p.N, 3 + vac)
                q = np.arange(p.size, dtype=float)
                with self.assertRaises(ValueError):
                    p.energy(q)
                q[:p.M] = q[-p.M:] = 0.
                self.assertEqual(p.free, slice(2, -2))
                self.assertEqual(p.eta(q)[0, 0], 2.)
                np.testing.assert_allclose(p.xi_half(q)[0], [2 * np.sqrt(6.), 2.5])
                result = p.energy(q)
                np.testing.assert_allclose(result["wp"], q @ p.W.matvec(q))
                np.testing.assert_allclose(result["wk"], q @ p.K.matvec(q))
                np.testing.assert_allclose(result["wp"], result["wpsi"] @ (p.ni*np.diff(p.s)))
                np.testing.assert_array_equal(p.K.matvec(q)[(2*p.ni+1)*p.M:], 0.)
                write_vector(Path(d) / "vec", q)
                v = (Path(d) / "vec").read_bytes()
                self.assertEqual(struct.unpack_from("<i", v)[0], p.size)
                np.testing.assert_array_equal(np.frombuffer(v, "<f8", offset=4), q)
            _synthetic_file(path, 2, corrupt=True)
            with self.assertRaisesRegex(ValueError, "asymmetric"):
                load_matrix(path)
            path.write_bytes(path.read_bytes()[:-1])
            with self.assertRaisesRegex(ValueError, "length"):
                load_matrix(path)
            _synthetic_file(path, 0)
            with path.open("r+b") as stream:
                stream.seek(struct.calcsize("<8s3i"))
                stream.write(struct.pack("<i", 4))
            with self.assertRaisesRegex(ValueError, "header"):
                load_matrix(path)
            with self.assertRaises(ValueError):
                write_vector(Path(d) / "vec", [np.nan])

    @unittest.skipUnless(os.environ.get("TERPS_AUDIT_DIR"), "optional native capture")
    def test_captured_vector(self):
        """Set TERPS_AUDIT_DIR to the output of TERPS_EXPORT=1 TERPS_CAPTURE=1."""
        folder = Path(os.environ["TERPS_AUDIT_DIR"])
        p = load_matrix(folder / "pencil.bin")
        q = np.fromfile(folder / "reference.bin", dtype="<f8")
        self.assertEqual(q.size, p.size)
        np.testing.assert_allclose(np.linalg.norm(q), 1., atol=1.e-10)
        result = p.energy(q)
        np.testing.assert_allclose(result["wp"], q @ p.W.matvec(q), atol=1.e-10, rtol=1.e-7)
        np.testing.assert_allclose(result["wk"], q @ p.K.matvec(q), atol=1.e-12)
        # fort.22 is a formatted native output, not reconstructed from the matrix.
        with (folder / "fort.22").open() as stream:
            header = stream.readline()
            self.assertEqual((int(header[:3]), int(header[3:6])), (p.ni, p.M))
            native = float(header[6:])
            np.testing.assert_allclose(result["wp"] / result["wk"], native, rtol=1.e-5)
            for expected in (p.pressure, p.iota, result["wpsi"][:p.ni]):
                series = []
                while len(series) < p.ni:
                    line = stream.readline().rstrip()
                    self.assertTrue(line)
                    series.extend(float(line[i:i+15]) for i in range(0, len(line), 15))
                np.testing.assert_allclose(series, expected, atol=1.e-11, rtol=1.e-6)

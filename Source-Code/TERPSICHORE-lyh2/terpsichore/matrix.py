"""Real symmetric hybrid-element pencil assembled by MTASKA + FILTER.

One cell couples (X_i, Y_i, X_{i+1}); X is on nodes and Y on cells.
The principal X blocks B already include both adjacent cell contributions.
The row order agrees with PAMERA/UBXRHS, not concatenated [all X, all Y].
W includes FILTER's negative-Jacobian correction; no further sign change.
K has a nullspace: vacuum displacements contribute to W, not to inertia.
"""
from dataclasses import dataclass
from pathlib import Path
import struct

import numpy as np


@dataclass(frozen=True)
class Blocks:
    """Unique blocks of [[B_i,E_i,C_i],[E_i.T,D_i,G_i],[C_i.T,G_i.T,B_{i+1}]]."""

    B: np.ndarray
    E: np.ndarray
    C: np.ndarray
    D: np.ndarray
    G: np.ndarray

    def __post_init__(self):
        n, m, d = self.D.shape
        if (n < 1 or m < 1 or m != d or self.B.shape != (n + 1, m, m)
                or any(t.shape != (n, m, m) for t in (self.E, self.C, self.G))):
            raise ValueError("invalid element dimensions")

    @property
    def N(self):
        return self.D.shape[0]

    @property
    def M(self):
        return self.D.shape[1]

    @property
    def size(self):
        return (2 * self.N + 1) * self.M

    def matvec(self, z):
        """Apply the symmetric operator, without forming a global matrix."""
        q = np.asarray(z).reshape(2 * self.N + 1, self.M)
        x, y = q[::2], q[1::2]
        out = np.empty(q.shape, dtype=np.result_type(self.B, q))
        u, v = out[::2], out[1::2]
        mv = np.einsum
        mv("ijk,ik->ij", self.B, x, out=u)
        mv("ijk,ik->ij", self.D, y, out=v)
        u[:-1] += mv("ijk,ik->ij", self.E, y)
        u[:-1] += mv("ijk,ik->ij", self.C, x[1:])
        u[1:] += mv("ijk,ij->ik", self.C, x[:-1])
        u[1:] += mv("ijk,ij->ik", self.G, y)
        v += mv("ijk,ij->ik", self.E, x[:-1])
        v += mv("ijk,ik->ij", self.G, x[1:])
        return out.ravel()

    def as_bsr(self, *, compact=False):
        """SciPy block-sparse representation, optionally omitting exact zero blocks."""
        from scipy.sparse import bsr_matrix
        indices, indptr = [], [0]
        blocks = []

        def append(j, block):
            if compact and not np.any(block):
                return
            blocks.append(block)
            indices.append(j)

        for i in range(self.N + 1):
            j = 2 * i
            if i:
                append(j - 2, self.C[i - 1].T)
                append(j - 1, self.G[i - 1].T)
            append(j, self.B[i])
            if i < self.N:
                append(j + 1, self.E[i])
                append(j + 2, self.C[i])
            indptr.append(len(indices))
            if i < self.N:
                append(j, self.E[i].T)
                append(j + 1, self.D[i])
                append(j + 2, self.G[i])
                indptr.append(len(indices))
        data = np.asarray(blocks, dtype=np.float64).reshape(-1, self.M, self.M)
        return bsr_matrix((data, indices, indptr), shape=(self.size, self.size))


@dataclass(frozen=True)
class Pencil:
    W: Blocks
    K: Blocks
    ni: int
    modelk: int
    shift: float
    walf: float
    m: np.ndarray
    n: np.ndarray
    ql: np.ndarray
    s: np.ndarray
    iota: np.ndarray
    pressure: np.ndarray
    # [cell, (BU, BL), packed-upper-column]. Only these triangles are defined.
    element_diagonals: np.ndarray

    @property
    def N(self):
        return self.W.N

    @property
    def M(self):
        return self.W.M

    @property
    def size(self):
        return self.W.size

    @property
    def free(self):
        """Retain all Y and all interior X, including vacuum coordinates."""
        return slice(self.M, -self.M)

    def xi(self, z):
        """Regularized Xi coefficients on the full grid, including both ends."""
        return np.asarray(z).reshape(2 * self.N + 1, self.M)[::2]

    def eta(self, z):
        """Eta coefficients on the half grid, including vacuum if present."""
        return np.asarray(z).reshape(2 * self.N + 1, self.M)[1::2]

    def xi_half(self, z):
        """PARVEC's plasma AM, i.e., undo the m=1 regularization at cell centers."""
        x = self.xi(z)[:self.ni + 1]
        sh = (self.s[1:self.ni + 1] + self.s[:self.ni]) * 0.5
        return (x[:-1] + x[1:]) * 0.5 / sh[:, None] ** self.ql

    def energy(self, z):
        """Reconstruct ENERGY's WPSI and WP independently of assembled B.

        The axis and outer-wall X rows are artificial constraint pivots;
        ENERGY uses different sentinel diagonals there. Set those X values
        to zero, never integrate the artificial constraint energies.
        """
        if np.iscomplexobj(z) or not np.isfinite(z).all():
            raise ValueError("expected a finite real eigenvector")
        q = np.asarray(z, dtype=np.float64).ravel()
        x, y = self.xi(q), self.eta(q)
        scale = np.max(np.abs(q))
        if scale == 0 or np.max(np.abs(x[[0, -1]])) > 1e-10 * scale:
            raise ValueError("zero vector or nonzero displacement at constrained endpoints")
        # In a near-marginal branch individual cell terms can exceed the
        # total potential energy by many orders of magnitude.
        x, y = x.astype(np.longdouble), y.astype(np.longdouble)
        x[[0, -1]] = 0.
        j, k = np.tril_indices(self.M)
        weights = np.where(j == k, 1., 2.)
        cell = np.empty(self.N, dtype=np.longdouble)
        for i, (bu, bl) in enumerate(self.element_diagonals):
            cell[i] = (np.dot(bu, weights * x[i, j] * x[i, k])
                       + np.dot(bl, weights * x[i+1, j] * x[i+1, k]))
        for factor, a, block, b in (
                (1, y, self.W.D, y), (2, x[:-1], self.W.E, y),
                (2, x[:-1], self.W.C, x[1:]), (2, y, self.W.G, x[1:])):
            cell += factor * np.einsum("ij,ijk,ik->i", a, block, b)
        return {"wp": float(cell.sum()), "wk": float(q @ self.K.matvec(q)),
                "wpsi": np.asarray(cell / (self.ni * np.diff(self.s)), dtype=np.float64)}


_HEADER = struct.Struct("<8s4i2d")


def load_matrix(path: Path) -> Pencil:
    """Read the little-endian, record-marker-free TERPSWK2 interchange.

    Keep the unshifted data memory-mapped. The exporter writes transposed
    arrays F, A, H instead of E, C, G so that NumPy sees C-contiguous blocks.
    """
    path = Path(path)
    with path.open("rb") as stream:
        header = stream.read(_HEADER.size)
    if len(header) != _HEADER.size:
        raise ValueError("truncated matrix header")
    magic, ni, n, m, modelk, shift, walf = _HEADER.unpack(header)
    if magic != b"TERPSWK2" or not (0 < ni <= n and m > 0) or modelk not in (0, 1, 2, 3):
        raise ValueError("invalid matrix header")
    if not (np.isfinite([shift, walf]).all() and walf > 0):
        raise ValueError("nonphysical normalization or nonfinite eigenvalue shift")
    terms = (2*m + n + 1 + 2*ni + 2*(5*n + 1)*m*m + n*m*(m+1))
    if path.stat().st_size != _HEADER.size + 8 * terms:
        raise ValueError("matrix length does not match grid and mode counts")
    data = np.memmap(path, mode="r", dtype="u1")
    pos = _HEADER.size

    def take(*shape, dtype="<f8"):
        nonlocal pos
        array = np.ndarray(shape, dtype=dtype, buffer=data, offset=pos)
        pos += array.nbytes
        if not np.isfinite(array).all():
            raise ValueError("nonfinite matrix data")
        return array

    ms, ns = take(m, dtype="<i4"), take(m, dtype="<i4")
    ql, s, iota, pressure = take(m), take(n+1), take(ni), take(ni)
    if s[0] != 0 or s[ni] != 1 or not np.all(np.diff(s) > 0):
        raise ValueError("invalid plasma or vacuum radial mesh")

    def read_form():
        form = Blocks(take(n+1, m, m), *(take(n, m, m) for _ in range(4)))
        for a in (form.B, form.D):
            if not np.array_equal(a, a.swapaxes(1, 2)):
                raise ValueError("asymmetric diagonal block")
        if any(np.any(a) for a in (form.C[0], form.E[0], form.C[-1], form.G[-1])):
            raise ValueError("coupling to constrained endpoints")
        return form

    w, k = read_form(), read_form()
    if not (np.array_equal(w.B[0], 2*np.eye(m)) and np.array_equal(w.B[-1], 4*np.eye(m))):
        raise ValueError("unexpected boundary pivots")
    if (np.any(k.B[0]) or np.any(k.B[ni+1:]) or np.any(k.B[-1])
            or any(np.any(a[ni:]) for a in (k.E, k.C, k.D, k.G))):
        raise ValueError("nonzero inertia on constrained or vacuum-only rows")
    local = take(n, 2, m*(m+1)//2)
    j, l = np.tril_indices(m)
    for i in range(1, n):
        if not np.array_equal(w.B[i, j, l], local[i-1, 1] + local[i, 0]):
            raise ValueError("assembled W does not match element diagonals")
    return Pencil(w, k, ni, modelk, shift, walf, ms, ns, ql, s, iota, pressure, local)


def write_vector(path: Path, z):
    """Save the real, interleaved X/Y vector for native postprocessing."""
    if np.iscomplexobj(z) or not np.isfinite(z).all() or not np.any(z):
        raise ValueError("expected a finite nonzero real vector")
    v = np.asarray(z, dtype="<f8").ravel()
    with Path(path).open("wb") as stream:
        stream.write(struct.pack("<i", v.size))
        v.tofile(stream)

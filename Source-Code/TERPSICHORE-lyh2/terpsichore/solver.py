"""Shift-invert Krylov solution of a singular-mass real symmetric pencil.

Use general Arnoldi: K can have a vacuum nullspace, and (W-sigma K)^-1 K
is not Euclidean symmetric. Only the shifted pencil must be invertible.
"""
import warnings
from dataclasses import replace
from time import perf_counter

import numpy as np
from scipy.linalg import lu_factor, lu_solve, LinAlgWarning
from scipy.sparse.linalg import LinearOperator, eigs


def _lu(a):
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        return lu_factor(a, overwrite_a=False)


class BlockLU:
    """Condense Y independently, then factor the tridiagonal X Schur system.

    The factors are reused throughout Arnoldi. No explicit inverse or dense
    global matrix is formed. Pivoting is local; a singular pivot block is a
    numerical failure, not a reason to regularize the physics silently.
    """
    def __init__(self, p):
        w, k, sigma = p.W, p.K, p.shift
        self.n, self.m = w.N, w.M
        self.y_lu, self.x_lu = [], []
        self.left = np.empty_like(w.E)
        self.right = np.empty_like(w.G)
        self.upper = np.empty_like(w.C)
        self.gain = np.empty_like(w.C)
        b = w.B - sigma*k.B
        for i in range(w.N):
            e = w.E[i]-sigma*k.E[i]
            g = w.G[i]-sigma*k.G[i]
            lu = _lu(w.D[i]-sigma*k.D[i])
            self.y_lu.append(lu)
            l, r = self.left[i], self.right[i]
            l[:] = lu_solve(lu, e.T)
            r[:] = lu_solve(lu, g)
            b[i] -= e @ l
            b[i+1] -= g.T @ r
            self.upper[i] = w.C[i]-sigma*k.C[i]-e @ r
        for i in range(w.N):
            lu = _lu(b[i])
            self.x_lu.append(lu)
            u = self.upper[i]
            self.gain[i] = lu_solve(lu, u)
            b[i+1] -= u.T @ self.gain[i]
        self.x_lu.append(_lu(b[-1]))

    def solve(self, rhs):
        q = np.array(rhs, dtype=float, copy=True).reshape(2*self.n+1, self.m)
        x, y = q[::2], q[1::2]
        x[:-1] -= np.einsum("ijk,ij->ik", self.left, y)
        x[1:] -= np.einsum("ijk,ij->ik", self.right, y)
        for i in range(self.n):
            x[i] = lu_solve(self.x_lu[i], x[i], check_finite=False)
            x[i+1] -= self.upper[i].T @ x[i]
            y[i] = lu_solve(self.y_lu[i], y[i], check_finite=False)
        x[-1] = lu_solve(self.x_lu[-1], x[-1], check_finite=False)
        for i in reversed(range(self.n)):
            x[i] -= self.gain[i] @ x[i+1]
        y -= np.einsum("ijk,ik->ij", self.left, x[:-1])
        y -= np.einsum("ijk,ik->ij", self.right, x[1:])
        return q.ravel()


def evaluate(p, z, tolerance, normalize=True):
    """Check the original, unshifted problem, not just a Ritz estimate."""
    z = np.asarray(z, dtype=np.float64).copy()
    kinetic = float(z @ p.K.matvec(z))
    if not np.isfinite(kinetic) or kinetic == 0:
        raise ArithmeticError("degenerate kinetic energy")
    if normalize:
        z /= np.copysign(np.sqrt(abs(kinetic)), z[np.argmax(abs(z))])
    # Accumulate the residual in extended precision where available. Test
    # the actual double-precision vector written to disk, not hidden digits.
    x = z.astype(np.longdouble)
    w, k = p.W.matvec(x), p.K.matvec(x)
    wp, wk = float(x @ w), float(x @ k)
    value = wp / wk
    norm = np.linalg.norm
    defect = float(norm(w-value*k))
    scale = norm(w)+abs(value)*norm(k)
    residual = float(defect/scale) if scale else 0.
    energy = p.energy(z)
    agreement = abs(wp-energy["wp"]) <= 2e-10*max(1., abs(wp))
    if not np.isfinite([value,wp,wk,residual]).all() or not agreement:
        raise ArithmeticError("nonfinite eigenpair or inconsistent cell energy")
    amp = np.max(abs(p.xi_half(z)),axis=0)
    j = int(np.argmax(amp))
    growth = -np.sign(value)*np.sqrt(abs(value)/p.walf)
    # MODELK=2/3 inherit a questionable inertia projection; do not certify.
    cell_agreement = abs(wp - energy["wp"]) <= 1.e-5 * abs(wp)
    accepted = bool(wk > 0 and residual <= tolerance and cell_agreement and p.modelk in (0,1))
    report = dict(eigenvalue=value, wp=wp, wk=wk, wp_cells=energy["wp"],
                  residual=residual, defect=defect, accepted=accepted, cell_agreement=cell_agreement,
                  growth=float(growth), dominant_mn=[int(p.m[j]), int(p.n[j])])
    return report, z, energy["wpsi"]


def refine(p, result, tol):
    """Mixed precision residual correction on a single isolated Ritz branch.

    Factor just off the Ritz value, not directly at a singular pivot.
    Never adopt a candidate with worse residual or large branch rotation.
    """
    report, z, _ = result
    value = report["eigenvalue"]
    if report["residual"] < 0.2*tol or report["wk"] <= 0 or p.modelk > 1:
        return result, 0
    sigma = value - max(abs(value)*1e-3, 1.e-12)
    try:
        correction = BlockLU(replace(p, shift=sigma))
    except (LinAlgWarning, np.linalg.LinAlgError):
        return result, 0
    x = z.astype(np.longdouble)
    steps = 0
    for _ in range(4):
        w, k = p.W.matvec(x), p.K.matvec(x)
        r = w - (x @ w)/(x @ k)*k
        x -= correction.solve(r)
        if not np.isfinite(x).all() or np.linalg.norm(x-z) > 0.01*np.linalg.norm(z):
            break
        candidate = evaluate(p, x, tol)
        steps += 1
        if candidate[0]["residual"] < result[0]["residual"]:
            result = candidate
        if result[0]["residual"] < .2*tol:
            break
    return result, steps


def solve(p, options):
    start = perf_counter()
    if options["device"] == "cpu":
        mass = p.K.matvec
    else:
        from .warp_ops import WarpForm
        mass = WarpForm(p.K, options["device"])
    lu = BlockLU(p)
    t1 = perf_counter()
    count = 0

    def action(x):
        nonlocal count
        count += 1
        return lu.solve(mass(x))

    size = p.W.size
    op = LinearOperator((size,size), matvec=action, dtype=np.float64)
    k = options["eigenpairs"]
    if size < k+2:
        raise ValueError("increase the grid or request fewer eigenpairs")
    v = np.random.default_rng(271828).normal(size=size)
    v[:p.M] = v[-p.M:] = 0.
    tol = options["residual_tolerance"]
    mu, vectors = eigs(op, k=k, v0=v, ncv=min(options["krylov_dimension"],size),
                       maxiter=options["max_iterations"], which="LM",
                       tol=max(1e-14,min(1e-11, tol*1e-5)))
    t2 = perf_counter()
    pairs = []
    for j in np.argsort(-abs(mu)):
        z = vectors[:,j]
        z = z*np.exp(-1j*np.angle(z[np.argmax(abs(z))]))
        if (abs(mu[j]) < np.finfo(float).tiny or abs(mu[j].imag)>1e-9*abs(mu[j])
                or np.linalg.norm(z.imag)>1e-7*np.linalg.norm(z.real)):
            raise ArithmeticError("non-real or infinite eigenpair; inspect the inertia and shift")
        z = z.real.copy()
        z[:p.M] = z[-p.M:] = 0.
        result = evaluate(p,z,tol)
        initial = result[0]["residual"]
        result, steps = refine(p,result,tol)
        result[0].update(initial_residual=initial, correction_steps=steps)
        result[0]["ritz_value"] = float(p.shift+1./mu[j].real)
        pairs.append(result)
    return pairs, dict(applications=count, factor_seconds=t1-start, arnoldi_seconds=t2-t1,
                       verification_seconds=perf_counter()-t2,
                       residual_mantissa_bits=np.finfo(np.longdouble).nmant+1)

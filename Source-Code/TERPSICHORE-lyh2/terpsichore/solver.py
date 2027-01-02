"""Shift-invert Krylov solution of a singular-mass real symmetric pencil.

For A = W - sigma K = LL^T use symmetric Lanczos on L^-1 K L^-T.
Otherwise use Arnoldi on A^-1 K, which is not Euclidean symmetric.
Neither path inverts K: pseudo-vacuum inertia may be exactly zero.
"""
import warnings
from dataclasses import replace
from time import perf_counter

import numpy as np
from scipy.linalg import cholesky, lu_factor, lu_solve, LinAlgWarning, solve_triangular
from scipy.linalg.blas import dtrsv
from scipy.sparse.linalg import LinearOperator, eigs, eigsh
from threadpoolctl import threadpool_limits


def _lu(a):
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        return lu_factor(a, overwrite_a=False)


class BlockCholesky:
    """Exact shifted solve when *all* local and Schur pivots are SPD.

    Eliminate the cell Y's first. Store L_y^-1 [E.T, G] and L_x^-1 U
    rather than the two-sided solves. Never infer definiteness from the
    sign of the shift or of a Rayleigh quotient. No pivot perturbation.
    """
    def __init__(self, p):
        w, k, sigma = p.W, p.K, p.shift
        self.n, self.m = w.N, w.M
        self.left = np.empty_like(w.E)
        self.right = np.empty_like(w.G)
        self.upper = np.empty_like(w.C)
        self.ys, self.xs = [], []
        b = w.B - sigma*k.B
        for i in range(w.N):
            y = cholesky(w.D[i]-sigma*k.D[i], lower=True)
            self.ys.append(y)
            l, r = self.left[i], self.right[i]
            l[:] = solve_triangular(y, (w.E[i]-sigma*k.E[i]).T, lower=True)
            r[:] = solve_triangular(y, w.G[i]-sigma*k.G[i], lower=True)
            b[i] -= l.T @ l
            b[i+1] -= r.T @ r
            x = cholesky(b[i], lower=True)
            self.xs.append(x)
            u = self.upper[i]
            u[:] = solve_triangular(x, w.C[i]-sigma*k.C[i]-l.T @ r, lower=True)
            b[i+1] -= u.T @ u
        self.xs.append(cholesky(b[-1], lower=True))

    def forward(self, rhs):
        q = np.array(rhs, dtype=float, copy=True).reshape(2*self.n+1, self.m)
        x, y = q[::2], q[1::2]
        # Visit each X pivot directly after its last incident Y.
        for i in range(self.n):
            y[i] = dtrsv(self.ys[i], y[i], lower=1, overwrite_x=1)
            x[i] -= self.left[i].T @ y[i]
            x[i+1] -= self.right[i].T @ y[i]
            x[i] = dtrsv(self.xs[i], x[i], lower=1, overwrite_x=1)
            x[i+1] -= self.upper[i].T @ x[i]
        x[-1] = dtrsv(self.xs[-1], x[-1], lower=1, overwrite_x=1)
        return q.ravel()

    def backward(self, rhs):
        q = np.array(rhs, dtype=float, copy=True).reshape(2*self.n+1, self.m)
        x, y = q[::2], q[1::2]
        x[-1] = dtrsv(self.xs[-1], x[-1], lower=1, trans=1, overwrite_x=1)
        for i in reversed(range(self.n)):
            x[i] -= self.upper[i] @ x[i+1]
            x[i] = dtrsv(self.xs[i], x[i], lower=1, trans=1, overwrite_x=1)
            y[i] -= self.left[i] @ x[i]
            y[i] -= self.right[i] @ x[i+1]
            y[i] = dtrsv(self.ys[i], y[i], lower=1, trans=1, overwrite_x=1)
        return q.ravel()

    def solve(self, rhs):
        return self.backward(self.forward(rhs))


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


def evaluate(p, z, tolerance, normalize=True, *, residual_out=None):
    """Check the original, unshifted problem, not just a Ritz estimate."""
    if np.iscomplexobj(z) or np.shape(z) != (p.size,):
        raise ValueError("expected a single real eigenvector of the pencil dimension")
    z = np.array(z, dtype=np.float64, copy=True)
    if not np.isfinite(z).all() or not 0 < tolerance < 1:
        raise ValueError("expected a finite vector and residual tolerance in (0,1)")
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
    if not np.isfinite(wk) or wk == 0.:
        raise ArithmeticError("degenerate kinetic energy after normalization")
    value = wp / wk
    norm = np.linalg.norm
    residual_vector = w - value*k
    if residual_out is not None:
        residual_out[:] = residual_vector
    defect = float(norm(residual_vector))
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
                  growth=float(growth), dominant_mn=[int(p.m[j]), int(p.n[j])] if amp[j] else None)
    return report, z, energy["wpsi"]


def _factor(p):
    try:
        return BlockCholesky(p)
    except np.linalg.LinAlgError:
        pass
    # Release the failed factor's traceback before allocating the fallback.
    return BlockLU(p)


def refine(p, result, tol, residual=None):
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
        correction = _factor(replace(p, shift=sigma))
    except (LinAlgWarning, np.linalg.LinAlgError):
        return result, 0
    x = z.astype(np.longdouble)
    steps = 0
    for iteration in range(4):
        if iteration == 0 and residual is not None:
            r = residual
        else:
            w, k = p.W.matvec(x), p.K.matvec(x)
            r = w - (x @ w)/(x @ k)*k
        x -= correction.solve(r)
        if not np.isfinite(x).all() or np.linalg.norm(x-z) > 0.01*np.linalg.norm(z):
            break
        candidate = evaluate(p, x, tol)
        steps += 1
        if (candidate[0]["wk"] > 0 and candidate[0]["cell_agreement"]
                and candidate[0]["residual"] < result[0]["residual"]):
            result = candidate
        if result[0]["residual"] < .2*tol:
            break
    return result, steps


def _mass_action(p):
    """Specialize only verified zero blocks; keep full K for final checks."""
    k, ni = p.K, p.ni
    if any(np.any(a) for a in (k.E, k.G, k.B[ni+1:], k.C[ni:], k.D[ni:])):
        return k.matvec
    b, c, d = k.B[:ni+1], k.C[:ni], k.D[:ni]

    def action(z):
        q = np.asarray(z).reshape(-1, k.M)
        x, y = q[:2*ni+1:2], q[1:2*ni:2]
        out = np.zeros_like(q, dtype=np.float64)
        u = out[:2*ni+1:2]
        u[:] = (b @ x[..., None])[..., 0]
        u[:-1] += (c @ x[1:, :, None])[..., 0]
        u[1:] += (c.transpose(0, 2, 1) @ x[:-1, :, None])[..., 0]
        out[1:2*ni:2] = (d @ y[..., None])[..., 0]
        return out.ravel()
    return action


def solve(p, options):
    # Many small dependent triangular solves saturate memory bandwidth
    # before a large BLAS team can amortize its synchronization costs.
    threads = 1 if p.M <= 512 else options.get("threads", 1)
    with threadpool_limits(limits=threads, user_api="blas"):
        pairs, metrics = _solve(p, options)
    metrics["solver_blas_threads"] = threads
    return pairs, metrics


def _solve(p, options):
    size, k = p.W.size, options["eigenpairs"]
    # X is constrained on the axis and at the outer boundary; vacuum
    # variables have no inertia. Never request the infinite part of W - λK.
    max_rank = (2*p.ni - int(p.ni == p.N))*p.M
    if not 1 <= k <= min(size-2, max_rank):
        raise ValueError("increase the grid or request fewer eigenpairs")
    start = perf_counter()
    if options["device"] == "cpu":
        mass = _mass_action(p)
    else:
        from .warp_ops import WarpForm
        mass = WarpForm(p.K, options["device"])
    lu = _factor(p)
    symmetric = isinstance(lu, BlockCholesky)
    factor_name = type(lu).__name__
    t1 = perf_counter()
    count = 0

    def action(x):
        nonlocal count
        count += 1
        if symmetric:
            return lu.forward(mass(lu.backward(x)))
        return lu.solve(mass(x))

    op = LinearOperator((size,size), matvec=action, dtype=np.float64)
    v = np.random.default_rng(271828).normal(size=size)
    v[:p.M] = v[-p.M:] = 0.
    tol = options["residual_tolerance"]
    krylov = eigsh if symmetric else eigs
    mu, vectors = krylov(op, k=k, v0=v, ncv=min(options["krylov_dimension"],size),
                       maxiter=options["max_iterations"], which="LM",
                       tol=max(1e-14,min(1e-11, tol*1e-5)))
    if symmetric:
        for j in range(k):
            vectors[:, j] = lu.backward(vectors[:, j])
    del op, lu, mass
    t2 = perf_counter()
    pairs = []
    for j in np.argsort(-abs(mu)):
        z = vectors[:,j]
        z = z*np.exp(-1j*np.angle(z[np.argmax(abs(z))]))
        if (not np.isfinite(mu[j]) or abs(mu[j]) < np.finfo(float).tiny
                or abs(mu[j].imag)>1e-9*abs(mu[j])
                or np.linalg.norm(z.imag)>1e-7*np.linalg.norm(z.real)):
            raise ArithmeticError("non-real or infinite eigenpair; inspect the inertia and shift")
        z = z.real.copy()
        z[:p.M] = z[-p.M:] = 0.
        residual = np.empty(p.size, dtype=np.longdouble)
        result = evaluate(p,z,tol,residual_out=residual)
        initial = result[0]["residual"]
        result, steps = refine(p,result,tol,residual)
        result[0].update(initial_residual=initial, correction_steps=steps)
        result[0]["ritz_value"] = float(p.shift+1./mu[j].real)
        pairs.append(result)
    checks = _check_independence(p, pairs)
    return pairs, dict(**checks, applications=count, factorization=factor_name,
                       krylov_method="Lanczos" if symmetric else "Arnoldi",
                       factor_seconds=t1-start, krylov_seconds=t2-t1,
                       arnoldi_seconds=0. if symmetric else t2-t1,
                       verification_seconds=perf_counter()-t2,
                       residual_mantissa_bits=np.finfo(np.longdouble).nmant+1)


def _check_independence(p, pairs):
    """Avoid certifying repeated directions after independent Ritz corrections.

    Test the K-Gram matrix, not eigenvalue gaps: a repeated eigenvalue
    may legitimately have several independent vectors. Never invert K.
    """
    # A nonpositive-inertia diagnostic must not exempt other eligible
    # vectors in the same solve from the independence check.
    pairs = [pair for pair in pairs if pair[0]["wk"] > 0]
    if len(pairs) < 2 or p.modelk > 1:
        return {}
    v = np.stack([z / np.sqrt(r["wk"]) for r, z, _ in pairs])
    gram = np.column_stack([v @ p.K.matvec(z) for z in v])
    eig = np.linalg.eigvalsh((gram + gram.T)*.5)
    independent = bool(eig[0] > np.sqrt(np.finfo(float).eps)*eig[-1])
    if not independent:
        for report, _, _ in pairs:
            report["accepted"] = False
    return dict(independent=independent, min_kinetic_gram=float(eig[0]))

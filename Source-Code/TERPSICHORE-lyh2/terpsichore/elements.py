"""Python hybrid radial finite elements, derived from EPFL TERPSICHORE 1.2.

Apache-2.0; see native/srcs/tprgl5_block_ap.f (LHSMAT, RHSMAT) and
tprgl0_block_ap.f (MTASKA, FILTER). All mode pairs in one upper triangle
are evaluated together. Only the current cell's Fourier integrals are needed.
The independent variable is s (not sqrt(s)); ql regularizes Xi at the axis.
"""
import numpy as np

from .matrix import Blocks, Pencil


def _empty(n, m):
    return Blocks(np.zeros((n+1, m, m)), *(np.zeros((n, m, m)) for _ in range(4)))


def _symmetric(block, a, b, values):
    block[a, b] = values
    block[b, a] = values


def _plasma(f, i, a, b, coeff, w, k, ds, si):
    """Return packed BU, BL and the inertia contributions to the two nodes.

    W here is still unfiltered. C1 and C4 in particular need BOTH index
    orders. Do not transpose a whole block as a substitute for the lower
    triangle formula in the mixed X,Y terms.
    """
    c0, c1, c2, _, c4, c5, c6, _, c8, c9, c10, c11 = (
        t[a, b] if t is not None else None for t in coeff
    )
    c1t, c4t = coeff[1][b, a], coeff[4][b, a]
    dsvar = f.ni * ds
    dt = 2. / ds
    ft, fp = f.ftp[i], f.fpp[i]
    ci, cj = f.ci[i], f.cj[i]
    t1 = fp * cj - ft * ci
    t2 = fp * f.ftpp[i] - ft * f.fppp[i]
    t4 = cj * f.fppp[i] - ci * f.ftpp[i]
    t5 = t1 / si
    if not np.isfinite(t1) or t1 == 0:
        raise ValueError(f"cell {i}: singular Boozer flux/current determinant")
    qa, qb = f.ql[a], f.ql[b]
    inv = 0.5 * dsvar / si**f.ql
    sa, sb = inv[a], inv[b]
    ss = sa * sb / dsvar
    pm = f.m * fp - f.n * ft
    cm = f.m * ci - f.n * cj
    pa, pb = pm[a], pm[b]
    ca, cb = cm[a], cm[b]

    cross = dt * (pb*c1 + pa*c1t - 2*c2 - (2*t4 - (qa+qb)*t5)*c0)
    grad = (dt*dt*t1)*c0
    bu, bl = (grad + cross + c9)*ss, (grad - cross + c9)*ss
    _symmetric(w.D[i], a, b, (pa*pb*c6 + ca*cb*c0) / t1 * dsvar)
    e, g = w.E[i], w.G[i]
    g[a, b] = sb * (dt*ca*c0 + (
        pa*(pb*c4 - t1*c5 - t2*c6) + ca*(c2 - pb*c1 + (t4 - qb*t5)*c0)
    ) / t1)
    if i == 0:
        # Xi_axis=0: only the outer node couples to the first Y.
        g[b, a] = sa * (dt*cb*c0 + (
            pb*(pa*c4t - t1*c5 - t2*c6) + cb*(c2 - pa*c1t + (t4 - qa*t5)*c0)
        ) / t1)
        bu = -(a == b).astype(float)
    else:
        skew = pb*c1 - pa*c1t + (qb - qa)*t5*c0
        w.C[i, a, b] = ss * (-grad + c9 + dt*skew)
        w.C[i, b, a] = w.C[i, a, b] - 2*dt*ss*skew
        e[a, b] = sa * (-dt*cb*c0 + (
            pb*(pa*c4t - t1*c5 - t2*c6) + cb*(c2 - pa*c1t + (t4 - qa*t5)*c0)
        ) / t1)
        g[b, a] = e[a, b] + 2*dt*sa*cb*c0
        e[b, a] = g[a, b] - 2*dt*sb*ca*c0

    # RHSMAT includes the Jacobian sign here, independently of FILTER.
    # Reduced and physical models differ through C8/C10/C11 in FOURIN.
    h = 0.5 / si**f.ql
    inertia = -dsvar * (h[a]*h[b]) * c8
    _symmetric(k.D[i], a, b, -dsvar*c10)
    xy = (-dsvar * h[:, None]) * coeff[11]
    k.G[i] = xy.T
    if i:
        _symmetric(k.C[i], a, b, inertia)
        k.E[i] = xy
    return bu, bl, inertia


def _vacuum(f, i, a, b, coeff, w, ds):
    """Pressureless shearless continuation; no pseudo-plasma kinetic energy."""
    c1, c2, c3, c4, c5, c6 = (t[a, b] for t in coeff[1:7])
    c4t, c5t = coeff[4][b, a], coeff[5][b, a]
    dsvar, dt = f.ni * ds, 2. / ds
    ft, fp = f.ftp[f.ni], f.fpp[f.ni]
    pm = f.m * fp - f.n * ft
    pa, pb = pm[a], pm[b]
    # n is the full toroidal mode number. Integer products of the native
    # int32 indices can wrap and reverse the sign of the vacuum energy.
    ms, ns = np.asarray(f.m, dtype=float), np.asarray(f.n, dtype=float)
    ma, mb = ms[a], ms[b]
    na, nb = ns[a], ns[b]
    grad = dt*dt * (fp*fp*c6 + 2*ft*fp*c2 + ft*ft*c1)
    fa, fb = dt*pb*(fp*c4 + ft*c5), dt*pa*(fp*c4t + ft*c5t)
    hh = pa*pb*c3
    bu = 0.25 * (grad + fa + fb + hh) * dsvar
    bl = 0.25 * (grad - fa - fb + hh) * dsvar
    w.C[i, a, b] = 0.25 * (-grad + fa - fb + hh) * dsvar
    w.C[i, b, a] = 0.25 * (-grad - fa + fb + hh) * dsvar
    fa = dt * (mb*(fp*c2 + ft*c1) + nb*(fp*c6 + ft*c2))
    fb = dt * (ma*(fp*c2 + ft*c1) + na*(fp*c6 + ft*c2))
    ha, hb = pa*(mb*c5t + nb*c4t), pb*(ma*c5 + na*c4)
    w.E[i, a, b] = 0.5 * (fa + ha) * dsvar
    w.E[i, b, a] = 0.5 * (fb + hb) * dsvar
    w.G[i, a, b] = 0.5 * (-fb + hb) * dsvar
    w.G[i, b, a] = 0.5 * (-fa + ha) * dsvar
    _symmetric(w.D[i], a, b, (ma*mb*c1 + na*nb*c6 + (ma*nb + mb*na)*c2)*dsvar)
    return bu, bl


@np.errstate(divide="raise", invalid="raise", over="raise")
def assemble(f, coefficients) -> Pencil:
    """Consume exactly one ordered C0..C11 sequence per radial interval.

    f contains half-grid flux functions and the full mesh including vacuum.
    f.ftp[ni] and f.fpp[ni] are the interface values used in the vacuum.
    Neither a wall node nor the axis carries inertia; a plasma-vacuum
    interface, in contrast, is a free node receiving plasma inertia.
    """
    n, m = len(f.s) - 1, len(f.m)
    if not 1 <= f.ni <= n or not m or getattr(f, "igreen", 0) != 0:
        raise ValueError("invalid dimensions or unsupported IGREEN")
    if f.modelk not in (0, 1, 2, 3):
        raise ValueError("unknown kinetic model")
    if (not np.isfinite(f.s).all() or f.s[0] != 0 or f.s[f.ni] != 1
            or np.any(np.diff(f.s) <= 0)):
        raise ValueError("invalid radial mesh")
    if not (np.isfinite([f.shift, f.walf]).all() and f.walf > 0):
        raise ValueError("invalid shift or Alfvén normalization")
    w, k = _empty(n, m), _empty(n, m)
    # Native file packs upper triangles in column-major order.
    b, a = np.tril_indices(m)
    local = np.empty((n, 2, len(a)))
    previous_mass = 0.
    count = 0
    for i, cell in enumerate(coefficients):
        if i >= n or len(cell) != 12:
            raise ValueError("wrong interval count or C0..C11 sequence length")
        count += 1
        ds = f.s[i+1] - f.s[i]
        si = 0.5 * (f.s[i+1] + f.s[i])
        needed = (0, 1, 2, 4, 5, 6, 8, 9, 10, 11) if i < f.ni else range(1, 7)
        if any(cell[j] is None or cell[j].shape != (m, m) for j in needed):
            raise ValueError(f"cell {i}: missing or malformed Fourier integrals")
        if i < f.ni:
            bu, bl, mass = _plasma(f, i, a, b, cell, w, k, ds, si)
        else:
            bu, bl = _vacuum(f, i, a, b, cell, w, ds)
            mass = 0.
        if i == n-1:
            # Conducting wall with vacuum, or the fixed plasma edge without it.
            bl = -3. * (a == b)
            for form in (w, k):
                form.C[i].fill(0.)
                form.G[i].fill(0.)
        local[i, 0], local[i, 1] = -bu, -bl
        if i:
            _symmetric(w.B[i], a, b, local[i-1, 1] + local[i, 0])
            _symmetric(k.B[i], a, b, previous_mass + mass)
        previous_mass = mass
    if count != n:
        raise ValueError(f"expected {n} intervals, got {count}")
    # FILTER corrects the negative Jacobian on the potential side only.
    # B was assembled from the already negated element diagonals.
    for block in (w.E, w.C, w.D, w.G):
        np.negative(block, out=block)
    w.B[0], w.B[-1] = 2*np.eye(m), 4*np.eye(m)
    for block in (w.B, w.E, w.C, w.D, w.G, k.B, k.E, k.C, k.D, k.G, local):
        if not np.isfinite(block).all():
            raise ValueError("nonfinite element matrix")
    return Pencil(w, k, f.ni, f.modelk, f.shift, f.walf, f.m, f.n, f.ql,
                  f.s, f.iota, f.pressure, local)

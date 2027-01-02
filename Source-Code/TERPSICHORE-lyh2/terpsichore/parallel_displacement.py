"""Plasma half-grid parallel amplitude, after EPFL TERPSICHORE 1.2 PARVEC.

Apache-2.0; see native/srcs/tprgl0_block_ap.f. This is a reconstruction
diagnostic only; no values are fed back to the variational eigensolver.
"""
import numpy as np


def parallel_displacement(f, z, coefficients):
    """Return real RMU[plasma_cell, mode], or None if it is not defined.

    Consume a fresh coefficient iterator and stop at the interface. As in
    PARVEC, abs(m*FPP - n*FTP) < 1e-12 is replaced by positive 1e-12.
    Expose the mask for this regularization; these entries are not a
    resolved parallel displacement at a rational surface. MODELK=1 has
    no PARVEC reconstruction. Do not substitute zero when P' vanishes.
    """
    if np.iscomplexobj(z) or not np.isfinite(z).all():
        raise ValueError("expected a finite real eigenvector")
    f.rmu_regularized = None
    if f.modelk == 1:
        return None
    ni, m = f.ni, len(f.m)
    if np.any(f.pp[:ni] == 0.) or np.any(f.ftp[:ni] == 0.):
        return None
    q = np.asarray(z, dtype=np.float64).reshape(2*len(f.s)-1, m)
    x, y = q[::2], q[1::2]
    # Work in real FP64 even for manufactured integer flux profiles: an
    # integer denominator would round the rational-surface floor to zero.
    den = (np.asarray(f.fpp[:ni], dtype=float)[:, None] * f.m
           - np.asarray(f.ftp[:ni], dtype=float)[:, None] * f.n)
    if not np.isfinite(den).all():
        raise ValueError("nonfinite PARVEC resonance denominator")
    f.rmu_regularized = np.abs(den) < 1.e-12
    den[f.rmu_regularized] = 1.e-12
    result = np.empty((ni, m))
    data = iter(coefficients)
    for i in range(ni):
        try:
            c = next(data)
        except StopIteration as ex:
            raise ValueError("missing plasma PARVEC cell") from ex
        h = (f.s[i]+f.s[i+1])*.5
        dt = 2. / (f.s[i+1] - f.s[i])
        factor = .5 / h**f.ql
        # Group the three angular contractions; ql belongs to the trial
        # harmonic (column), m to the projected harmonic (row).
        xi = factor * (x[i]+x[i+1])
        dxi = dt * factor * (x[i+1]-x[i]) - f.ql/h * xi
        source = -((c[7] / f.pp[i]) @ xi) - c[8] @ dxi
        source += f.m * (c[10] @ y[i]) / f.ftp[i]
        result[i] = source / den[i]
    if not np.isfinite(result).all():
        raise ValueError("nonfinite PARVEC reconstruction")
    return result

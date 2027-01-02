"""VMEC-coordinate equilibrium reconstruction (EQINVM → VEQREC).

Derived from SPC-EPFL TERPSICHORE 1.2, tprgl0_block_ap.f and
tprgl1_block_ap.f, Apache-2.0. Arrays have radius first. Real-space fields
have NJ*NK columns with theta fast. Half-grid arrays omit the axis placeholder.
The pressure and magnetic normalization follow fort.18, not SI pressure.
"""
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from threadpoolctl import threadpool_limits

from .config import _modes, validate_modes
from .equilibrium import Equilibrium, read_legacy


def _grid(ni, ivac, dsvac, lmeshv):
    s = np.arange(ni + 1, dtype=float) / ni
    if ivac:
        k = np.arange(1, ivac + 1, dtype=float)
        dv = np.exp(1. - ivac / k) if not lmeshv else (k / ivac)**lmeshv
        s = np.r_[s, 1. + dsvac * dv]
    if not np.isfinite(s).all() or np.any(np.diff(s) <= 0):
        raise ValueError("degenerate radial mesh")
    return s


def _wall(f):
    """EQINVM prescribed-wall spectrum. Nwall already uses full torus n."""
    f.rmxwal = f.rinwal = f.rmxpvi = f.rinpvi = 0.
    if f.ivac == 0 or f.nowall != 1:
        return
    f.mwall = np.array([0, 0, 0, 1, 1, 1, 1, 1, 2, 3, 3, 2, 2])
    f.nwall = f.npwall * np.array([0, 1, 2, -1, 0, 1, 2, 3, 0, 1, 2, 3, 4])
    r, z = np.zeros((2, 13))
    r[0], r[1], z[1] = f.gwall, f.drwal, f.dzwal
    r[4] = z[4] = .5 * (1 + f.ewall) * f.awall
    r[5] = .5 * (1 - f.ewall) * f.awall
    z[5] = -r[5]
    r[9] = r[10] = z[9] = .5 * f.dwall
    z[10] = -r[10]
    f.frwall, f.fzwall = r, z
    if f.npwall:
        f.rmxwal, f.rinwal = r[0] + r[4], r[0] - r[4]
    else:
        f.rmxwal = r.sum()
        f.rinwal = f.rmxwal - 2 * r[[3, 4, 5, 9, 10]].sum()


def _half(full, m):
    """INTEXT: interpolate the regular coefficient after factoring out s^(m/2)."""
    i = np.arange(2., len(full))[:, None]
    out = np.empty_like(full[1:])
    out[0] = np.where(m == 0, .5 * (full[0] + full[1]), .5**(.5*m) * full[1])
    out[1:] = (.5 * ((i-.5)/i)**(.5*m) * full[2:]
               + .5 * ((i-.5)/(i-1))**(.5*m) * full[1:-1])
    return out


def _geometry(f, data):
    """COSPOL, LGIKVM and INTEXT; no interpolation of the VMEC Jacobian."""
    f.mx, f.nx = data.modes.T
    # R, Z and J are edited below. Even if the input is already stored as
    # contiguous channel planes, keep the original equilibrium untouched.
    planes = data.coefficients.transpose(2, 0, 1)
    r, z, jac = (q.copy(order="C") for q in planes[:3])
    sig, tau, parallel, perp = map(np.ascontiguousarray, planes[3:])
    iz = (f.mx == 1) & (f.nx == 0)
    sign = np.sign(z[-1, iz].item())
    z *= sign
    jac *= sign
    f.eps = 1. / r[-1, (f.mx == 0) & (f.nx == 0)].item()
    f.el = f.tpi / f.eps * data.inverse_period
    r[0, f.mx > 0] = z[0, f.mx > 0] = 0.
    f.frv, f.fzv = r, z
    phase = f.mx[:, None]*f.pol - f.nx[:, None]*f.tor
    co, si = np.cos(phase), np.sin(phase)
    f.r = _half(r, f.mx) @ co
    f.z = _half(z, f.mx) @ si
    f.vjac, f.sigmav, f.tauv, f.parpv, f.perpv = (
        a[1:] @ co for a in (jac, sig, tau, parallel, perp))
    # FILTER in the stability stage assumes a negative oriented Jacobian.
    if np.any(f.vjac >= 0.) or np.any(f.sigmav <= 0.):
        raise ValueError("expected negative oriented VMEC Jacobian and positive sigma")
    rv = r @ co
    rt, zt = -(r*f.mx) @ si, (z*f.mx) @ co
    rp, zp = (r*f.nx) @ si, -(z*f.nx) @ co
    scale = f.sigmav / f.vjac

    def weighted(a):
        return .5 * (a[1:] + a[:-1]) * scale

    return weighted(rp*rp + zp*zp + rv*rv), -weighted(rt*rp + zt*zp), weighted(rt*rt + zt*zt)


def _lambda_indices(m, n, nj, nk):
    # A cosine moment with phase m*theta-n*NFP*zeta is Re FFT[-n,m].
    # Equal frequencies modulo (NK,NJ) are equal on the collocation grid,
    # including the Nyquist bin. The individual lambda modes must not alias.
    def idx(a, b):
        return (-b % nk) * nj + a % nj

    slot = idx(m, n)
    conjugate = idx(-m, -n)
    if np.any(slot == conjugate) or len(np.unique(np.minimum(slot, conjugate))) != len(m):
        # The (0,0) gauge is already omitted. A self-conjugate Nyquist
        # mode has zero sine samples, even if its cosine derivative exists.
        raise ValueError("lambda spectrum aliases on the selected angular grid; increase nj/nk")
    delta = idx(m[:, None] - m, n[:, None] - n)
    total = idx(m[:, None] + m, n[:, None] + n)
    return slot, delta, total


def _lambda_plan(m, n, indices):
    """Pack only the upper triangle consumed by DPOTRF, once per mesh."""
    _, delta, total = indices
    i, j = np.triu_indices(len(m))
    return (i, j, delta[i,j], total[i,j], m[i]*m[j],
            m[i]*n[j]+n[i]*m[j], n[i]*n[j])


def _lamnew(g, m, n, indices, ftp, fpp, plan=None):
    """Galerkin solve for the nonconstant part of Ψ=FTP θ − FPP φ + λ.

    Use the product-to-sum identity for two cosines, evaluating all three
    metric moments by FFT instead of materializing the LSS × NJK array.
    After a common minus sign the normal matrix is SPD for a regular metric
    with negative Jacobian and positive sigma. Do not invert or regularize it.
    """
    slot, delta, total = indices
    moments = np.fft.fft2(g, axes=(-2, -1)).real.reshape(3, -1)
    pp, tp, tt = moments[:, slot]
    rhs = 2. * (m * (ftp*pp - fpp*tp) - n * (ftp*tp - fpp*tt))
    i, j, diff, add, mm, mn, nn = plan if plan is not None else _lambda_plan(m, n, indices)
    upper = -(moments[0, diff] + moments[0, add]) * mm
    upper += (moments[1, diff] + moments[1, add]) * mn
    upper -= (moments[2, diff] + moments[2, add]) * nn
    a = np.zeros(delta.shape, order="F")
    a[i,j] = upper
    factor = cho_factor(a, overwrite_a=True, check_finite=True)
    return cho_solve(factor, rhs)


def _lambda(f, pp, tp, tt, threads=1):
    """LAMCAL_TRP. The derivative of the sine series uses signed full-torus n."""
    phase = f.mb[:, None]*f.pol - f.nb[:, None]*f.tor
    f.tcos, f.tsin = np.cos(phase), np.sin(phase, out=phase)
    indices = _lambda_indices(f.ml, f.nl // f.nper, f.nj, f.nk)
    plan = _lambda_plan(f.ml, f.nl, indices)
    f.fvl = np.empty((f.ni, f.lmnl))
    def surface(i):
        g = np.stack([pp[i], tp[i], tt[i]]).reshape(3, f.nk, f.nj)
        f.fvl[i] = _lamnew(g, f.ml, f.nl, indices, f.ftp[i], f.fpp[i], plan)
    # Independent radial systems, no reductions across surfaces. Avoid
    # multiplying the user thread budget by the BLAS worker count.
    workers = min(threads, f.ni, max(1, (512 << 20)//(48*f.lmnl**2)))
    if workers > 1:
        with threadpool_limits(1, user_api="blas"), ThreadPoolExecutor(workers) as pool:
            list(pool.map(surface, range(f.ni)))
    else:
        for i in range(f.ni):
            surface(i)
    # The (0,0) gauge coefficient is zero. Use the same trigonometric tables
    # later consumed by VMTOBO, including non-leading (0,0) if present.
    coeff = np.insert(f.fvl, f.lmnb0, 0., axis=1)
    f.vl = coeff @ f.tsin
    psit = f.ftp[:f.ni, None] + (coeff*f.mb) @ f.tcos
    psip = -f.fpp[:f.ni, None] - (coeff*f.nb) @ f.tcos
    f.vbp = pp*psit + tp*psip
    f.vbt = -(tp*psit + tt*psip)
    f.vbsq = (f.vbp*psit - f.vbt*psip) / f.vjac / f.sigmav
    if not np.isfinite(f.vbsq).all() or np.any(f.vbsq <= 0):
        raise ValueError("invalid reconstructed |B|^2")
    f.civ = -f.vbp.mean(axis=1)
    f.cjv = f.vbt.mean(axis=1)
    f.vvp = -f.vjac.mean(axis=1)
    f.wmagv = .5 * (f.vbsq*f.vjac).mean(axis=1) * np.diff(f.s[:f.ni+1])
    f.parpav = (f.vjac*f.parpv).mean(axis=1)


def _force(f):
    """VFORCE interior diagnostics; pad the unused final entry with zero."""
    inv = 2. / (f.s[2:f.ni+1] - f.s[:f.ni-1])

    def mean(a):
        return .5 * (a[1:f.ni] + a[:f.ni-1])

    ci, cj, dp = [inv * np.diff(a) for a in (f.civ, f.cjv, f.pth)]
    v, hot = mean(f.vvp), mean(f.parpav)
    x, y = cj * mean(f.fpp), ci * mean(f.ftp)
    force = x - y + hot
    norm = abs(x) + abs(y) + abs(hot) + abs(v * dp)
    error = np.divide(force - v * dp, norm, out=np.zeros_like(norm), where=norm != 0)
    f.civp, f.cjvp, f.pvpi, f.parpvi, f.pvp, f.equiv = (
        np.r_[a, 0.] for a in (ci, cj, dp, hot, force/v, error))


def reconstruct(path, config) -> SimpleNamespace:
    """Solve the λ PDE from mixed-grid arrays or a legacy equilibrium path."""
    data = path if isinstance(path, Equilibrium) else read_legacy(path)
    info = data.info
    validate_modes(config, info["nfp"], info["ns"], data.modes)
    f = SimpleNamespace(**{k: v for name in ("grid", "physics", "boundary", "spectrum",
                                             "iteration", "output")
                           for k, v in config[name].items()})
    f.djp, f.shift = f.deltajp, f.al0
    f.ni, f.nper, f.lmnv = info["ns"] - 1, info["nfp"], info["mnmax"]
    f.nvi, f.njk = f.ni + f.ivac, f.nj * f.nk
    f.pi, f.tpi = np.pi, 2. * np.pi
    f.dth, f.dph = 1./f.nj, 1./f.nk
    f.dtdp = f.dth*f.dph
    f.pol = f.tpi*f.dth * np.tile(np.arange(f.nj), f.nk)
    f.tor = f.tpi*f.dph * np.repeat(np.arange(f.nk), f.nj) / f.nper
    f.gam, f.alpha = data.gamma, data.alpha
    f.volume = f.walf = info["volume"]
    f.s = _grid(f.ni, f.ivac, f.dsvac, f.lmeshv)
    iota, _, f.pth, flux, vp = data.profiles[1:].T
    # Last slot reserved for pseudo-vacuum; never use it in plasma differences.
    f.ftp, f.fpp = np.r_[flux, 0.], np.r_[iota*flux, 0.]
    f.aiota = f.iota = f.fpp[:-1] / flux
    f.pressure = f.pth
    f.am = (f.pth if f.gam == 0 else f.pth**(1./f.gam)) * vp
    pairs = sorted((m, n*f.nper) for n, row in _modes(config["spectrum"], "boozer")
                   for m in row)
    f.lmnb, f.lmnl, f.lmnb0 = len(pairs), len(pairs) - 1, pairs.index((0, 0))
    f.mb, f.nb = np.array(pairs).T
    f.ml, f.nl = np.delete(np.array(pairs), f.lmnb0, axis=0).T
    _wall(f)
    _lambda(f, *_geometry(f, data), threads=config.get("runtime", {}).get("threads", 1))
    _force(f)
    return f

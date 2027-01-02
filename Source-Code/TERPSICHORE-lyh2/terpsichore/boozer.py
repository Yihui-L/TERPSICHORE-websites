"""Boozer map, equilibrium currents and local Mercier diagnostics.

Derived from SPC-EPFL's tprgl2_block_ap.f (Apache-2.0). Indices are zero
based; material half surfaces have no dummy axis entry. A table row is
(m, signed full-torus n) in phase m*theta - n*phi. The map is a *direct*
quadrature on nonuniform transformed angles, not a uniform-grid FFT.
"""
from __future__ import annotations

import numpy as np

_PHASE_ENTRIES = 524288  # 4 MiB of float64 per table


def _project_cpu(theta, phi, m, n, factors, channels):
    """Direct nonuniform moments; channels(i) yields nine even fields and odd Z.

    Reuse trigonometric factors across repeated m and |n|. The angles are
    paired samples, not a tensor grid: every matrix product contracts the
    *same* sample index in both factors. Keep direct sums for sparse tables.
    """
    um, im = np.unique(m, return_inverse=True)
    un, jn = np.unique(np.abs(n), return_inverse=True)
    sign = np.sign(n)
    ns, points = theta.shape
    even = np.empty((ns, len(m), 9))
    odd = np.empty((ns, len(m)))
    # Bound each phase table to ~4 MiB. Avoid forming a large Cartesian
    # product when very few of the requested mode pairs share frequencies.
    if len(um)*len(un) > 2*len(m) or len(um)+len(un) >= len(m):
        block = max(1, min(128, _PHASE_ENTRIES // points))
        for i in range(ns):
            values = channels(i)
            for start in range(0, len(m), block):
                idx = slice(start, start + block)
                phase = m[idx, None]*theta[i] - n[idx, None]*phi[i]
                even[i, idx] = (np.cos(phase) @ values[:9].T) * factors[idx, None]
                np.sin(phase, out=phase)
                odd[i, idx] = np.einsum("ij,j->i", phase, values[9]) * factors[idx]
        return even, odd

    block = max(1, _PHASE_ENTRIES // max(len(um), len(un)))
    for i in range(ns):
        values = channels(i)
        moments = np.zeros((len(m), 10))
        for start in range(0, points, block):
            idx = slice(start, start + block)
            mt = um[:, None]*theta[i, idx]
            np_angle = un[:, None]*phi[i, idx]
            cm, sm = np.cos(mt), np.sin(mt, out=mt)
            cn, sn = np.cos(np_angle), np.sin(np_angle, out=np_angle)
            # cos(A-B) = cos(A)cos(B) + sin(A)sin(B); n carries NFP.
            for k, v in enumerate(values[:9, idx]):
                cc = (cn*v) @ cm.T
                ss = (sn*v) @ sm.T
                moments[:, k] += cc[jn, im] + sign*ss[jn, im]
            # Only the odd channel uses sin(A-B).
            z = values[9, idx]
            sc = (cn*z) @ sm.T
            cs = (sn*z) @ cm.T
            moments[:, 9] += sc[jn, im] - sign*cs[jn, im]
        even[i] = moments[:, :9]*factors[:, None]
        odd[i] = moments[:, 9]*factors
    return even, odd


def _map_fourier(f, device="cpu"):
    """VMTOBO: transform geometry, |B|² and hot-species weighted moments."""
    m, n = f.mb, f.nb
    C, S = f.tcos, f.tsin
    ft, fp = f.ftp[:f.ni, None], f.fpp[:f.ni, None]
    ci, cj = f.civ[:, None], f.cjv[:, None]
    det = fp*cj - ft*ci
    z = f.lmnb0
    if not np.all(np.isfinite(det)) or np.any(det == 0) or np.any(ft == 0):
        raise ValueError("singular VMEC → Boozer transformation")
    # VQ is the single-valued part recovered from covariant components.
    # Only the n=0 terms need B_theta; (0,0) fixes the gauge.
    fvq = np.zeros((f.ni, len(m)))
    a, b = n != 0, (n == 0) & (m != 0)
    fvq[:, a] = -2*f.dtdp * (f.vbp @ C[a].T) / n[a]
    fvq[:, b] = 2*f.dtdp * (f.vbt @ C[b].T) / m[b]
    vq = fvq @ S
    lam = np.zeros_like(fvq)
    lam[:, (m != 0) | (n != 0)] = f.fvl
    alf_t = ((fp*fvq - ci*lam) / det * m) @ C
    gam_t = ((ft*fvq - cj*lam) / det * m) @ C
    theta = f.pol + (fp*vq - ci*f.vl) / det
    phi = f.tor + (ft*vq - cj*f.vl) / det
    weight = f.sigmav * f.vjac * f.vbsq / det
    if not np.isfinite(weight).all() or np.any(weight <= 0):
        raise ValueError("non-positive VMEC → Boozer angular Jacobian")
    f.angular_weight_mean = weight.mean(axis=1)

    factors = np.full(len(m), 2*f.dtdp)
    factors[z] = f.dtdp
    def channels(i):
        w, j = weight[i], f.vjac[i]
        return np.stack((f.r[i]*w, f.vbsq[i]*w, j, -gam_t[i], 1. + alf_t[i],
                         f.sigmav[i]*w, f.tauv[i]*w, j*f.parpv[i], j*f.perpv[i],
                         f.z[i]*w), axis=-2)

    if device == "cpu":
        even, f.fz = _project_cpu(theta, phi, m, n, factors, channels)
    else:
        from .warp_mapping import project
        moments = project(theta, phi, m, n, factors, channels(slice(None)), device)
        even, f.fz = moments[:, :, :9], moments[:, :, 9].copy()
    f.mapping_device = device
    (f.fr, f.fbsq, f.fbjac, phvt, phvp, f.fsigmb,
     f.ftaub, f.fgparp, f.fgperp) = np.ascontiguousarray(even.transpose(2, 0, 1))
    f.fphv = np.zeros_like(fvq)
    a, b = m != 0, (m == 0) & (n != 0)
    f.fphv[:, a] = phvt[:, a] / m[a]
    f.fphv[:, b] = -phvp[:, b] / n[b]


def _extint(f, threshold):
    """EXTINT: full-grid geometry from half-grid Boozer coefficients.

    Regularize R and Z by s^(m/2) before interior interpolation. The outer
    point instead uses linear extrapolation, and the toroidal correction
    uses ordinary interpolation at every interior node.
    """
    m = f.mb
    i = np.arange(1, f.ni, dtype=float)[:, None]
    left = .5 * (i/(i-.5))**(m/2.)
    right = .5 * (i/(i+.5))**(m/2.)

    def interpolate(x):
        nodes = np.zeros((f.ni+1, len(m)))
        nodes[1:-1] = left*x[:-1] + right*x[1:]
        nodes[0, m == 0] = 1.5*x[0, m == 0] - .5*x[1, m == 0]
        nodes[-1] = 1.5*x[-1] - .5*x[-2]
        return nodes

    f.fri, f.fzi = interpolate(f.fr), interpolate(f.fz)
    f.fphvi = np.zeros_like(f.fri)
    f.fphvi[1:-1] = .5 * (f.fphv[1:] + f.fphv[:-1])
    f.fphvi[-1] = 1.5*f.fphv[-1] - .5*f.fphv[-2]
    f.fphvi[:, f.lmnb0] = 0.
    f.ri, f.zi = f.fri @ f.tcos, f.fzi @ f.tsin
    f.phvi = f.tor + f.fphvi @ f.tsin
    f.active_boozer = np.maximum.reduce([
        np.max(np.abs(v), axis=0) for v in (f.fr, f.fz, f.fphv)
    ], initial=1.e-99) > threshold  # EXTINT diagnostic only; no truncation


def _metric(f):
    """METRIC: magnetic Jacobian and lower metric/J, not the geometric J."""
    C, S = f.tcos, f.tsin
    m, n = f.mb, f.nb
    f.r, f.z = f.fr @ C, f.fz @ S
    f.bsq = f.fbsq @ C
    f.gparp, f.gperp = f.fgparp @ C, f.fgperp @ C
    f.sigmab = f.fsigmb @ C
    f.phv = f.tor + f.fphv @ S
    rt, rp = (-m*f.fr) @ S, (n*f.fr) @ S
    zt, zp = (m*f.fz) @ C, (-n*f.fz) @ C
    phvt, phvp = (m*f.fphv) @ C, 1. + (-n*f.fphv) @ C
    ds = np.diff(f.s[:f.ni+1])[:, None]
    rs, zs, phvs = (np.diff(v, axis=0)/ds for v in (f.ri, f.zi, f.phvi))
    rr = f.r * f.r
    ft, fp = f.ftp[:f.ni, None], f.fpp[:f.ni, None]
    ci, cj = f.civ[:, None], f.cjv[:, None]
    if np.any(f.bsq <= 0) or np.any(f.sigmab <= 0):
        raise ValueError("non-positive reconstructed B² or sigma; check Boozer truncation")
    f.bjac = j = (fp*cj - ft*ci) / f.bsq / f.sigmab
    if np.any(j >= 0) or not np.isfinite(j).all():
        raise ValueError("expected negative finite Boozer Jacobian in TERPSICHORE convention")
    f.gttl = (rt*rt + rr*phvt*phvt + zt*zt) / j
    f.gtpl = cj/(ft*f.sigmab) - fp/ft*f.gttl
    f.gppl = -(fp*cj + ft*ci)/(f.sigmab*ft**2) + (fp/ft)**2*f.gttl
    f.gstl = (rs*rt + rr*phvs*phvt + zs*zt) / j
    f.gspl = (rs*rp + rr*phvs*phvp + zs*zp) / j
    f.gssl = (rs*rs + rr*phvs*phvs + zs*zs) / j
    f.j_geometry = f.r * (rs*(phvt*zp - phvp*zt) + phvs*(zt*rp - zp*rt)
                          + zs*(rt*phvp - rp*phvt))
    # Allocate the plasma part first; VACMET appends the pseudo-vacuum.
    f.gssu = np.zeros_like(j)
    f.vp = np.zeros(f.ni)


def _mid(v):
    return .5 * (v[:-1] + v[1:])


def _extrapolate(v):
    """Fill two missing half-cell endpoints with first-order extrapolation."""
    result = np.empty((len(v)+2,) + v.shape[1:])
    result[1:-1] = v
    result[0] = 2.*v[0] - v[1]
    result[-1] = 2.*v[-1] - v[-2]
    return result


def _to_centres(v):
    return np.r_[1.5*v[0] - .5*v[1], _mid(v), 1.5*v[-1] - .5*v[-2]]


def _profiles(f, p):
    """BOPHYS: flux functions, pressure choice, and radial differencing."""
    plasma = slice(0, f.ni)
    s = f.s[:f.ni+1]
    fp, ft = f.fpp[plasma], f.ftp[plasma]
    j = f.bjac[plasma]
    if p["lcurrf"] == 2:
        f.ci, f.cj = f.civ.copy(), f.cjv.copy()
    else:
        bp = f.gppl[plasma]*ft[:, None] + f.gtpl[plasma]*fp[:, None]
        bt = f.gtpl[plasma]*ft[:, None] + f.gttl[plasma]*fp[:, None]
        f.ci = -(bp*f.sigmab).mean(axis=1)
        f.cj = (bt*f.sigmab).mean(axis=1)
    f.vp[plasma] = -j.mean(axis=1)
    f.vp_geometry = -f.j_geometry.mean(axis=1)
    f.wmag = .5*(f.bsq*j).mean(axis=1)*np.diff(s)
    f.parpav = f.gparp.mean(axis=1)
    tsi = 2. / (s[2:] - s[:-2])
    vpi = _mid(f.vp[plasma])
    f.cipi, f.cjpi = tsi*np.diff(f.ci), tsi*np.diff(f.cj)
    f.pvpi = tsi*np.diff(f.pth)
    f.parpvi = _mid(f.parpav)
    terms = (f.cjpi*_mid(fp), -f.cipi*_mid(ft), f.parpvi, -vpi*f.pvpi)
    scale = sum(map(abs, terms))
    f.equi = np.divide(sum(terms), scale, where=scale != 0, out=np.zeros_like(scale))
    f.ppi_force = sum(terms[:3])/vpi
    f.pp = _to_centres(f.pvpi if p["lpress"] == 2 else f.ppi_force)
    f.cip, f.cjp = _to_centres(f.cipi), _to_centres(f.cjpi)
    tds = 2. / (s[3:] + s[2:-1] - s[1:-2] - s[:-3])
    f.fppp = _extrapolate(tds*(fp[2:] - fp[:-2]))
    f.ftpp = _extrapolate(tds*(ft[2:] - ft[:-2]))
    # This is J'/J, not the derivative of a stored logarithm.
    f.bjacs = _extrapolate(tds[:, None]*(j[2:] - j[:-2])/j[1:-1])


def _currents(f, p):
    """BOPHYS: magnetic differential equation or geometric sigma B_s."""
    n = f.ni
    ft, fp = f.ftp[:n, None], f.fpp[:n, None]
    ci, cj = f.ci[:, None], f.cj[:, None]
    det = cj*fp - ci*ft
    if np.any(det == 0.):
        raise ValueError("singular Boozer flux/current determinant")
    phase = f.mb*fp - f.nb*ft
    nonzero = (f.mb != 0) | (f.nb != 0)
    geometric = p["lcurrf"] == 9
    if geometric:
        f.sigbs = f.sigmab * (fp*f.gstl[:n] + ft*f.gspl[:n])
        fsigbs = 2*f.dtdp * (f.sigbs @ f.tsin.T)
        fsigbs[:, f.lmnb0] = 0.
    else:
        response = np.zeros_like(phase)
        a = phase[:, nonzero]
        denom = a*a + max(p["deltajp"], 1.e-16)*(a+fp)*(a+fp)
        if np.any(denom == 0.):
            raise ValueError("singular resonant current denominator")
        response[:, nonzero] = a / denom
        fsigbs = (f.pp[:, None]*f.fbjac + f.fgparp) * response
        f.sigbs = fsigbs @ f.tsin
        fparjp = (f.mb*ci - f.nb*cj) * f.pp[:, None] * f.fbjac / det * response
    fpark = (f.mb*ci - f.nb*cj) * fsigbs / det
    fpark[:, f.lmnb0] = (f.cj*f.cip - f.ci*f.cjp) / det[:, 0]
    f.parkur = fpark @ f.tcos
    if geometric:
        f.parjp = f.parkur / f.sigmab
    else:
        # Only this zero harmonic is scaled. PARKUR is never scaled.
        fparjp[:, f.lmnb0] = p["curfac"] * fpark[:, f.lmnb0]
        f.parjp = fparjp @ f.tcos
    f.gssu[:n] = det/(ft*ft)*f.sigmab*f.gttl[:n] - cj*cj/(ft*ft)
    f.taub = f.ftaub @ f.tcos
    f.pphotj = -(phase*(f.fgparp - f.fgperp)) @ f.tsin
    f.sigbs[0] = 2*f.sigbs[1] - f.sigbs[2]
    return phase


def _mercier(f, phase):
    """MERCIE columns: KO and noninteracting local criteria, before print signs.

    Vanishing shear or magnetic flux gradient makes the normalized local
    diagnostic undefined. Keep NaN and masks for these entries; no change
    is made to the stability operator or to the supplied pressure.
    """
    n = f.ni
    j, u = f.bjac[:n], f.gssu[:n]
    fp, ft = f.fpp[:n], f.ftp[:n]
    det = fp*f.cj - ft*f.ci
    t2 = f.cj*f.fppp - f.ci*f.ftpp
    t3 = t2 + f.cjp*fp - f.cip*ft
    bg = -(phase*f.fbjac) @ f.tsin
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        t0 = f.ftpp - ft*f.fppp/fp
        t1 = det/t0**2
        ratio = f.sigmab/f.taub
        grad = j*f.pp[:, None]*(1. + ratio) + f.gparp + ratio*f.gperp
        tension = det[:, None]*f.bjacs
        ko = grad/(1. + ratio) * (grad - tension + f.sigbs*bg/j + t3[:, None])
        ni = j*(f.sigmab*j*f.pp[:, None] - tension + t2[:, None])

        def pair(term, current, weight):
            wbar = weight.mean(axis=1)
            dper = term.mean(axis=1)/(fp*fp*det)
            # MERCIE: d = hq*dper - c*cov(w,J), h = hq*hdsq - hdsc**2.
            # Subtract a reference current before averaging, then evaluate
            # h as a weighted variance. Both cancel a flux-surface constant.
            c = t1*t0/fp
            delta = current - current[:, :1]
            delta -= delta.mean(axis=1, keepdims=True)
            cov = ((weight - wbar[:, None])*delta).mean(axis=1)
            d = t1*wbar*dper - c*cov
            delta -= ((weight*delta).mean(axis=1)/wbar)[:, None]
            h = c*c*wbar*(weight*delta*delta).mean(axis=1)
            # Equivalent positive-variance root without catastrophic
            # cancellation in d - sqrt(d*d+h) when d is positive.
            root = np.hypot(d, np.sqrt(h))
            ratio = np.where(d >= 0, -1./(d+root), (d-root)/h)
            secondary = np.where(h > 0., 1. + .5*ratio, np.nan)
            return .25 - d - h, secondary

        raw = np.column_stack((*pair(ko, f.parkur, 1./u),
                               *pair(ni*f.pp[:, None], f.parjp, f.sigmab/u)))
    f.glm_valid = np.isfinite(raw)
    f.mercier_valid = f.glm_valid.all(axis=1)
    f.glm = np.where(f.glm_valid, raw, np.nan)


def map_equilibrium(f, config):
    """Populate a reconstructed VMEC-stage namespace with the mapped fields."""
    if f.ni < 4 or np.any(np.diff(f.s[:f.ni+1]) <= 0):
        raise ValueError("need at least four ordered plasma intervals")
    p = config["physics"]
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        _map_fourier(f, config.get("runtime", {}).get("device", "cpu"))
        _extint(f, config["output"]["rplmin"])
        _metric(f)
        if f.ivac:
            from .vacuum import extend_vacuum
            extend_vacuum(f, config)
        _profiles(f, p)
        phase = _currents(f, p)
        if p["lpress"] != -9:
            _mercier(f, phase)
        else:
            f.glm = f.glm_valid = f.mercier_valid = None
    return f

"""Pseudo-vacuum geometry, port of EPFL TERPSICHORE 1.2 PLAVAC/CONWAL/VACMET.

Apache-2.0; see native/srcs/tprgl3_block_ap.f. This continues the *mapped*
interface into a pressureless, shearless region. It does not reconstruct an
external coil field. All 3-component arrays below are cylindrical (R, phi, Z);
the factor R in the phi basis is inserted when taking metric products.
"""
import warnings

import numpy as np


def _surface(m, n, co, sn, r, v, z):
    """Coordinates and both angular derivatives for m*theta - n*zeta."""
    surface = np.stack((r @ co, v @ sn, z @ sn))
    theta = np.stack(((-m*r) @ sn, (m*v) @ co, (m*z) @ co))
    zeta = np.stack(((n*r) @ sn, (-n*v) @ co, (-n*z) @ co))
    return surface, theta, zeta


def _plavac(f):
    """PVI values, radial slopes, and the angular derivatives of both."""
    i = f.ni
    a = 1.5 / (f.s[i] - f.s[i-1])
    b = 1. / (f.s[i] - f.s[i-2])
    basis = (f.mb, f.nb, f.tcos, f.tsin)
    pairs = ((f.fri, f.fr), (f.fphvi, f.fphv), (f.fzi, f.fz))
    edge = _surface(*basis, *(node[i] for node, _ in pairs))
    # The sine spectrum is the toroidal shift, not phi itself.
    edge[0][1] += f.tor
    edge[2][1] += 1.
    slopes = [(node[i]-node[i-1])*a - (half[i-1]-half[i-2])*b for node, half in pairs]
    return edge, _surface(*basis, *slopes)


def _conwal(f):
    """Explicit 13-mode wall prescribed in cylindrical angles (NOWALL=1)."""
    active = (f.frwall != 0.) | (f.fzwall != 0.)
    if np.any(f.nwall[active] % f.nper):
        raise ValueError("prescribed wall harmonics must respect equilibrium field periodicity")
    phase = f.mwall[:, None]*f.pol - f.nwall[:, None]*f.tor
    wall = _surface(f.mwall, f.nwall, np.cos(phase), np.sin(phase),
                    f.frwall, np.zeros_like(f.frwall), f.fzwall)
    wall[0][1] = f.tor
    wall[2][1] = 1.
    return wall


def _scaled_wall(f, edge, awall, wct):
    """Scale m>0 and apply the helical-axis radial correction, NOWALL=-1."""
    m0 = f.mb == 0
    scale = np.where(m0, 1., awall)
    r = f.fri[f.ni]
    wall = _surface(f.mb, f.nb, f.tcos, f.tsin, scale*r,
                    np.zeros_like(r), scale*f.fzi[f.ni])
    # phi=0 mean of theta=0 and pi; the odd poloidal terms cancel.
    torwal = (awall-1.) * np.sum(r[(~m0) & (f.mb % 2 == 0)]) * awall**wct
    candidates = np.flatnonzero(m0 & (np.abs(f.nb) == f.nper))
    if not candidates.size:
        raise ValueError("NOWALL=-1 requires the first helical m=0 harmonic")
    j = candidates[-1]
    wall[0][0] -= 0.5 * torwal * (1. + f.tcos[j])
    wall[2][0] -= 0.5 * torwal * f.nb[j] * f.tsin[j]
    for field, interface in zip(wall, edge):
        field[1] = interface[1]
    return wall


def _turnbull(f, edge, awall):
    """Normal offset on each toroidal plane (NOWALL=-2).

    The location uses the direct normal projection. Only the derivatives
    are reconstructed from the truncated Fourier analysis of that location.
    """
    p, pt, _ = edge
    dph = (2*np.pi / f.nper) / f.nk
    phi = np.arange(f.nk) * dph
    a = -f.nb[:, None]*phi
    diameter = f.fri[f.ni] @ (np.cos(a) - np.cos(f.mb[:, None]*np.pi+a))
    delta = np.repeat(0.5 * (awall-1.) * diameter, f.nj)
    tangent = np.sqrt(pt[0]*pt[0] + pt[2]*pt[2])
    if np.any(tangent <= 0) or np.any(delta <= 0):
        raise ValueError("nonpositive Turnbull wall offset or singular interface tangent")
    r = p[0] + delta*pt[2]/tangent
    z = p[2] - delta*pt[0]/tangent
    norm = np.where((f.mb == 0) & (f.nb == 0), 1., 2.) * f.dtdp
    frw = norm * (f.tcos @ r)
    fzw = norm * (f.tsin @ z)
    wall = _surface(f.mb, f.nb, f.tcos, f.tsin, frw, np.zeros_like(frw), fzw)
    wall[0][0] = r
    wall[0][2] = z
    for field, interface in zip(wall, edge):
        field[1] = interface[1]
    return wall


def _vacmet(edge, slopes, wall, t, b):
    """Jacobian and six covariant metric components divided by the Jacobian."""
    width, p, q = b["dsvac"], b["pvac"], b["qvac"]
    u = t / width
    use_wall = float(b["nowall"] != 0)
    a0 = 1. - use_wall*u**p
    a1 = t*(1. - use_wall*u**(p-1.))
    a2 = use_wall*u**q
    d0 = -use_wall*p/width*u**(p-1.)
    d1 = 1. - use_wall*p*u**(p-1.)
    d2 = use_wall*q/width*u**(q-1.)
    r = a0*edge[0][0] + a2*wall[0][0] + a1*slopes[0][0]
    ds = d0*edge[0] + d2*wall[0] + d1*slopes[0]
    dt = a0*edge[1] + a2*wall[1] + a1*slopes[1]
    dp = a0*edge[2] + a2*wall[2] + a1*slopes[2]
    jac = r * (ds[0]*(dt[1]*dp[2] - dp[1]*dt[2])
               + ds[1]*(dt[2]*dp[0] - dp[2]*dt[0])
               + ds[2]*(dt[0]*dp[1] - dp[0]*dt[1]))
    if not np.all(r > 0):
        raise ValueError("vacuum crosses the major axis")
    if not np.isfinite(jac).all() or not np.all(jac < 0):
        raise ValueError("singular or intersecting pseudo-vacuum surfaces")

    def metric(a, c):
        return (r*r*a[1]*c[1] + a[0]*c[0] + a[2]*c[2]) / jac

    # Historical name GSSU stores g_{s,zeta}/J *in the vacuum only*.
    return (jac, metric(dp, dp), metric(dt, dp), metric(dt, dt),
            metric(ds, dp), metric(ds, dt), metric(ds, ds))


def extend_vacuum(f, config):
    """Append vacuum half cells between METRIC and BOPHYS; modify f in place.

    VFORCE supplies the full s grid and two reserved flux-derivative slots.
    Plasma metric arrays have shape (ni, nj*nk), with theta the fast index.
    """
    count = config["grid"]["ivac"]
    if not count:
        return f
    ni = f.ni
    if (ni < 2 or len(f.s) != ni+count+1 or f.s[ni] != 1.
            or not np.all(np.diff(f.s) > 0)):
        raise ValueError("invalid PVI or pseudo-vacuum grid")
    b = config["boundary"]
    edge, slopes = _plavac(f)
    kind = b["nowall"]
    if kind == -2:
        wall = _turnbull(f, edge, b["awall"])
    elif kind == -1:
        wall = _scaled_wall(f, edge, b["awall"], config["physics"]["wct"])
    elif kind == 0:
        # Pure extrapolation. VACMET ignores the wall terms; save the
        # extrapolated outer surface for diagnostics.
        wall = tuple(a + b["dsvac"]*c for a, c in zip(edge, slopes))
    elif kind == 1:
        wall = _conwal(f)
    else:
        raise ValueError("unknown wall prescription")
    f.wall_min_radius = float(np.min(wall[0][0]))
    if not np.isfinite(f.wall_min_radius):
        raise ValueError("nonfinite wall radius")
    if f.wall_min_radius <= 0:
        if kind == -2:
            raise ValueError("conducting wall crosses the major axis")
        # The official QAS3 fit crosses R=0 between the last half-cell
        # and the ideal wall. Permit the numerical regression with a
        # warning, but never ignore an invalid sampled VACMET Jacobian.
        warnings.warn("nonpositive wall radius: numerical regression only; "
                      "the prescribed wall is not a physical toroidal surface",
                      RuntimeWarning, stacklevel=2)
    names = ("bjac", "gppl", "gtpl", "gttl", "gssu", "gstl", "gssl")
    shape = (count, f.nj * f.nk)
    vac = {name: np.empty(shape) for name in names}
    for j in range(count):
        t = 0.5*(f.s[ni+j] + f.s[ni+j+1]) - 1.
        for name, values in zip(names, _vacmet(edge, slopes, wall, t, b)):
            vac[name][j] = values
    for name in names:
        setattr(f, name, np.concatenate((getattr(f, name)[:ni], vac[name])))
    f.vp = np.r_[f.vp[:ni], -f.dtdp * vac["bjac"].sum(axis=1)]
    f.ftp[ni] = 1.5*f.ftp[ni-1] - 0.5*f.ftp[ni-2]
    f.fpp[ni] = 1.5*f.fpp[ni-1] - 0.5*f.fpp[ni-2]
    f.rpvi, f.vpvi, f.zpvi = edge[0]
    f.rwall, f.vwall, f.zwall = wall[0]
    return f

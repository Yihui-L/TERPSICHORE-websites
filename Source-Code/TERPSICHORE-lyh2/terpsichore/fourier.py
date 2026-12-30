"""Stability basis and energy-principle integrals (STABIN, FOURIN).

The physical toroidal index is signed, NOT divided by NFP on input. The
transform covers one field period. Products not periodic on that interval
are killed by summing the copies, not rounded to nearby Fourier bins.
"""
from types import SimpleNamespace
import struct
from pathlib import Path

import numpy as np

from .config import _modes


def read_fields(path):
    """Independent comparison path, not required by the Python solver."""
    buf = Path(path).read_bytes()
    header = struct.Struct("<8s7i3d")
    magic, ni, N, nj, nk, nper, M, model, shift, walf, cospar = header.unpack_from(buf)
    if magic != b"TERPSF02" or min(nj,nk,nper,M,ni) < 1 or ni > N:
        raise ValueError("unexpected equilibrium header")
    f = SimpleNamespace(ni=ni, nj=nj, nk=nk, nper=nper, modelk=model,
                        shift=shift, walf=walf, cospar=cospar)
    offset = header.size

    def take(*shape, dtype="<f8"):
        nonlocal offset
        arr = np.ndarray(shape, dtype=dtype, buffer=buf, offset=offset)
        offset += arr.nbytes
        return arr

    f.m, f.n = take(M,dtype="<i4"), take(M,dtype="<i4")
    f.ql, f.s, f.iota, f.pressure = take(M), take(N+1), take(ni), take(ni)
    f.ftp, f.fpp = take(ni), take(ni)
    if N > ni:
        f.ftp, f.fpp = np.append(f.ftp, take(1)), np.append(f.fpp, take(1))
    for name in "ci cj ftpp fppp cip cjp pp".split():
        setattr(f, name, take(ni))
    for name in "bjac bjacs sigbs sigmab taub gparp gperp pphotj parjp parkur".split():
        setattr(f, name, take(ni,nj*nk))
    for name in "gssl gstl gssu".split():
        setattr(f, name, take(N,nj*nk))
    f.gspl = take(ni,nj*nk)
    for name in "gppl gtpl gttl".split():
        setattr(f, name, np.vstack((np.zeros((ni,nj*nk)), take(N-ni,nj*nk))))
    if offset != len(buf):
        raise ValueError("unexpected equilibrium size")
    return f


def stability_basis(f, config):
    spec = config["spectrum"]
    if f.nper % spec["nsta"]:
        raise ValueError("incompatible periodicity")
    f.m, f.n = np.array([(m, n*f.nper//spec["nsta"])
                         for n, row in _modes(spec, "displacement") for m in row]).T
    f.ql = np.where(f.m == 1, config["physics"]["qn"], 0.)
    f.cospar = np.cos(2*np.pi*config["physics"]["parfac"])
    f.modelk = config["physics"]["modelk"]
    f.shift = config["iteration"]["al0"]
    f.iota, f.pressure = f.aiota, f.pth


class Projection:
    """Gather only the sum and difference frequencies of the selected modes."""
    def __init__(self, f):
        self.nk, self.nj, self.par = f.nk, f.nj, f.cospar
        self.masks = []
        for sign in (-1, 1):
            m = f.m[:,None] + sign*f.m
            n = f.n[:,None] + sign*f.n
            self.masks.append(((-n//f.nper) % f.nk, m % f.nj, n % f.nper == 0))

    def __call__(self, values, parity=-1, sine=False, *, both=False):
        # numpy uses exp(-ikx); the sine integral has the opposite sign.
        ft = np.fft.fft2(values.reshape(self.nk, self.nj), norm="forward")
        part = -ft.imag if sine else ft.real
        d, p = (np.where(keep, part[k,j], 0.) for k,j,keep in self.masks)
        if both:
            return d-self.par*p, d+self.par*p
        return d + (parity*self.par)*p


def _plasma(f, i, project):
    c = [None]*12
    fp, ft, ci, cj = f.fpp[i], f.ftp[i], f.ci[i], f.cj[i]
    fpp, ftp = f.fppp[i], f.ftpp[i]
    sr = (f.s[i]+f.s[i+1])*0.5
    t0 = fp*ftp-ft*fpp
    det = cj*fp-ci*ft
    t2, t3, t4 = t0/det, t0*t0/det, (cj*fpp-ci*ftp)/det
    t8 = cj*fpp-ci*ftp+f.cjp[i]*fp-f.cip[i]*ft
    jac, sb, sigma = f.bjac[i], f.sigbs[i], f.sigmab[i]
    gs = (sb/sigma-fp*f.gstl[i])/ft
    grad = f.pp[i]*jac
    if f.modelk in (1, 3):
        st = sigma/f.taub[i]
        pt = grad*(1+st)+f.gparp[i]+st*f.gperp[i]
        a0, a1, a2 = 1/st, sb/st, grad+f.gperp[i]
        a3 = sigma*f.gssl[i]-(1-1/st)*sb*sb/det
        a4 = sigma*(ci*f.gstl[i]+cj*gs)
        a5, a6 = f.parkur[i], f.gssu[i]
        a7 = (pt/(1+st)*f.bjacs[i] -
              ((f.gparp[i]-f.gperp[i])/(1+st)*(pt+t8)+sb*f.pphotj[i])/det)
    elif f.modelk in (0, 2):
        a0, a1, a2 = 1/sigma, sb/sigma, grad
        a3, a4 = f.gssl[i], ci*f.gstl[i]+cj*gs
        a5, a6, a7 = f.parjp[i], f.gssu[i]/sigma, grad*f.bjacs[i]
    else:
        raise ValueError("unknown kinetic model")
    for j, a in enumerate((a0,a1,a2,a3,a4,a5,a6,a7)):
        c[j] = project(a, 1 if j in (1,3,4) else -1, j in (1,4))
    if f.modelk < 2:
        c[8], plus = project(jac, both=True)
        c[10], c[11] = plus/(4*ft*ft), np.zeros_like(plus)
    else:
        # EPFL 1.2 FOURIN projects A10 with TSS, NOT TSC. Retain its
        # convention and check kinetic positivity instead of assuming it.
        c[8] = project(jac*jac*f.gssl[i])
        c[10] = project(jac*jac*a6/det, 1, True)
        c[11] = project(-jac*jac*(ci*f.gstl[i]+cj*f.gspl[i])/det, 1)
    p = f.m*fp-f.n*ft
    h = t4-f.ql/sr
    cross = p*(t2*c[4]+h[:,None]*c[1])
    c[9] = (c[7]+t0*c[5]+t3*c[6]+np.outer(h,h)*det*c[0]
            +(t4-(f.ql[:,None]+f.ql)/sr)*c[2]+np.outer(p,p)*c[3]-cross-cross.T)
    return c


def coefficients(f):
    """Stream integrals one interface cell at a time instead of allocating 12 cubes."""
    project = Projection(f)
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        for i in range(f.ni):
            yield _plasma(f,i,project)
        for i in range(f.ni,len(f.s)-1):
            c = [None]*12
            for j, a in enumerate((f.gppl,f.gtpl,f.gssl,f.gstl,f.gssu,f.gttl),1):
                c[j] = project(a[i], 1 if j in (3,4,5) else -1, j in (4,5))
            yield c

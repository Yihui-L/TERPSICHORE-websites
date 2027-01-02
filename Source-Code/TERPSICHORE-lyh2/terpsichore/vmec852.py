"""Restricted VMEC 8.52 formatted output (QAS3 layout, stellarator symmetry).

Input follows the geometry/profile columns in SPC-EPFL vmec2terps.f.
Do not guess another version's column offsets or accept asymmetric data.
"""
import numpy as np

from .equilibrium import _Data, _check, _mesh, _modes, _number, MU0


def read_vmec852(path):
    with path.open(encoding="ascii") as stream:
        def row(width, dtype=float):
            fields = stream.readline().split()
            _check(len(fields) == width, f"expected {width} values in VMEC 8.52 record")
            values = np.array([int(x) if dtype is int else _number(x) for x in fields])
            _check(np.isfinite(values).all(), "non-finite VMEC 8.52 data")
            return values

        _check(stream.readline().split() == ["VMEC", "VERSION", "=", "8.52"],
               "vmec852 requires a VMEC VERSION = 8.52 text file")
        wb, _, gamma, *_ = row(7)
        nfp, ns, mpol, ntor, count, size, _, _, asym, _, ier = map(int, row(11, int))
        _check(not asym and not ier, "require symmetric, normally terminated VMEC 8.52 input")
        _check(1 <= nfp <= 9999 and 5 <= ns <= 997 and 1 <= count <= size <= 37*61
               and mpol > 0 and ntor >= 0, "unsupported VMEC 8.52 dimensions")
        _, itse, nbsets, _, _, nstore = map(int, row(6, int))
        _check(nbsets == 0, "VMEC 8.52 magnetic diagnostic records are unsupported")
        _check(bool(stream.readline()), "missing mgrid record")
        rz = np.empty((ns, count, 2))
        jac = np.empty((ns, size))
        ordinary, nyquist = [], []
        for j in range(ns):
            for k in range(count):
                if j == 0:
                    ordinary.append(row(2, int))
                rz[j,k] = row(3)[:2]
            for k in range(size):
                if j == 0:
                    nyquist.append(row(2, int))
                jac[j,k] = row(7)[1]
        row(6*ns)  # full-mesh profiles; EQINVM needs the following half mesh
        half = row(10*(ns-1)).reshape(ns-1, 10)
        row(6)
        signgs = int(row(1, int)[0])
        _check(signgs == -1, "only VMEC 8.52 signgs=-1 supported")
        _check(bool(stream.readline()), "missing configuration identifier")
        reference = float(row(8)[-1])
    ordinary = _modes(np.array(ordinary), nfp)
    nyquist = _modes(np.array(nyquist), nfp)
    index = {pair:i for i, pair in enumerate(nyquist)}
    _check(set(ordinary) <= index.keys(), "ordinary mode missing from Nyquist table")
    rzj = np.zeros((ns, size, 3))
    rzj[:, [index[k] for k in ordinary], :2] = rz
    rzj[:, :, 2] = jac
    _check(rzj[-1,index[0,0],0] > 0 and rzj[-1,index[1,0],1] != 0.,
           "singular EQINVM edge geometry")
    profiles = np.zeros((ns,5))
    profiles[1:] = half[:,[0,1,2,4,7]]
    profiles[:,2] *= MU0
    profiles[:,3] *= -1
    volume = _mesh(jac, profiles, index[0,0], signgs=signgs)
    _check(reference > 0 and abs(volume-reference) <= 1e-5*reference,
           "VMEC 8.52 volume inconsistent with half-mesh vp")
    # Reproduce the 8.52 converter's legacy bookkeeping slots (nstore, itse),
    # not VMEC's itfsq/niter. Neither counter enters the physical arrays.
    data = _Data((wb,gamma,1./nfp,0.), (size,ns,mpol,ntor,count,1,nstore,itse,0),
                 np.array(nyquist), rzj, profiles)
    return data, dict(nfp=nfp, ns=ns, mnmax=size, volume=volume, volume_p=reference, wout_version=8.52,
                      max_m=max(m for m,n in nyquist), max_abs_n=max(abs(n) for m,n in nyquist)//nfp,
                      volume_relative_error=abs(volume-reference)/reference, ordinary_modes=count)

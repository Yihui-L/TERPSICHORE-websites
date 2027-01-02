"""Symmetric VMEC/DESC equilibria → the mixed-grid EQINVM interchange format.

R,Z are full-grid; J and the five profiles have an axis placeholder followed by
NS-1 cell centres. EQINVM/INTEXT does its own interpolation of R,Z. In
particular there is no half-to-full interpolation of J or dV/ds here.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from math import pi
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

import numpy as np


MU0 = 4 * pi * 1e-7  # VMEC/TERPSICHORE convention, not a CODATA substitution


def _hash(path):
    digest = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _modes(mn, nfp):
    _check(np.isfinite(mn).all() and np.all(np.abs(mn - np.rint(mn)) <= 1e-10),
           "non-integral Fourier mode")
    _check(np.all((mn[:, 0] >= 0) & (mn[:, 0] <= 36))
           and np.all(np.abs(mn[:, 1]) <= 30 * nfp), "EQINVM Fourier bounds exceeded")
    pairs = [tuple(map(int, row)) for row in np.rint(mn)]
    _check(all(n % nfp == 0 for m, n in pairs), "xn must be a multiple of NFP")
    _check(len(set(pairs)) == len(pairs), "duplicate Fourier mode")
    _check((0, 0) in pairs and (1, 0) in pairs, "EQINVM requires (0,0) and (1,0)")
    _check(all(m or n >= 0 for m, n in pairs), "noncanonical negative n at m=0")
    return pairs


def _mesh(jacobian, profiles, zero, *, signgs=None):
    """Also applied to pre-existing fort.18 files, independent of NetCDF."""
    for a in (jacobian, profiles):
        _check(np.isfinite(a).all(), "non-finite equilibrium data")
        _check(np.all(abs(a[0]) <= 1e-11 * np.maximum(1., np.max(abs(a), axis=0))),
               "invalid half-mesh axis placeholder")
    vp = profiles[:, 4]
    _check(np.all(vp[1:] > 0) and np.all(profiles[1:, 3] != 0),
           "expected positive vp and nonzero toroidal flux derivative")
    _check(np.allclose(abs(jacobian[:, zero]), vp, rtol=1e-11, atol=1e-13),
           "gmnc(0,0) inconsistent with vp")
    _check(np.all(np.sign(jacobian[1:, zero]) == np.sign(jacobian[1, zero])),
           "Jacobian orientation changes between surfaces")
    # VMEC bcovar: vp = signgs * <sqrt(g)>; gmnc(0,0) is this signed
    # angular mean. The axis placeholder carries no orientation information.
    if signgs is not None:
        _check(signgs in (-1, 1) and np.all(signgs * jacobian[1:, zero] > 0),
               "signgs inconsistent with gmnc(0,0) on the half mesh")
    return float(4 * pi**2 * vp.sum() / (len(vp) - 1))


@dataclass
class _Data:
    floats: tuple
    integers: tuple
    modes: np.ndarray
    rzj: np.ndarray
    profiles: np.ndarray


def _read_wout(path):
    from netCDF4 import Dataset

    with Dataset(path, "r") as nc:
        def read(key, shape=()):
            _check(key in nc.variables, f"missing wout variable: {key}")
            variable = nc.variables[key]
            _check(variable.shape == shape, f"{key}: expected {shape}, got {variable.shape}")
            data = variable[...]
            _check(not np.ma.is_masked(data) and np.isfinite(data).all(),
                   f"missing or non-finite {key}")
            return np.asarray(data, dtype=np.float64)

        def integer(key):
            value = read(key).item()
            _check(value.is_integer(), f"{key} is not an integer")
            return int(value)

        asym = "lasym__logical__" if "lasym__logical__" in nc.variables else "lasym"
        _check(not integer(asym), "LASYM=T equilibria are not supported")
        # A schema identifier, not the STELLOPT tag nor the DESC package version.
        # Older writers may omit it. Compatibility depends on the actual arrays.
        version = nc.variables.get("version_")
        schema = None
        if version is not None and version.shape == () and np.dtype(version.dtype).kind in "fiu":
            value = version[...]
            if not np.ma.is_masked(value) and np.isfinite(value):
                schema = float(value)
        if "ier_flag" in nc.variables:
            _check(integer("ier_flag") == 0, "VMEC ier_flag indicates abnormal termination")
        signgs = integer("signgs") if "signgs" in nc.variables else None
        nfp, ns, mpol, ntor, count, size = map(
            integer, ("nfp", "ns", "mpol", "ntor", "mnmax", "mnmax_nyq"))
        _check(1 <= nfp <= 9999 and 5 <= ns <= 997 and 1 <= count <= size <= 37 * 61,
               "invalid or unsupported wout dimensions")
        _check(mpol > 0 and ntor >= 0, "invalid VMEC truncation")
        # DESC's VMECIO.save omits these non-physical iteration counters.
        omitted = [k for k in ("itfsq", "niter") if k not in nc.variables]
        counters = [integer(k) if k not in omitted else 0 for k in ("itfsq", "niter")]
        ints = (size, ns, mpol, ntor, count, 1, *counters, 0)
        floats = (read("wb").item(), read("gamma").item(), 1. / nfp, 0.)

        def table(suffix, length):
            # Raw signed xn is the full-torus mode of cos(m*theta - xn*zeta).
            xm, xn = "xm" + suffix, "xn" + suffix
            values = np.column_stack([read(k, (length,)) for k in (xm, xn)])
            _check(nc.variables[xm].dimensions == nc.variables[xn].dimensions,
                   f"{xm} and {xn} must share a Fourier dimension")
            return _modes(values, nfp)

        ordinary = table("", count)
        nyquist = table("_nyq", size)
        index = {pair: i for i, pair in enumerate(nyquist)}
        _check(set(ordinary) <= index.keys(), "ordinary mode missing from Nyquist table")
        slots = [index[pair] for pair in ordinary]
        rzj = np.zeros((ns, size, 3))
        keys = ("iotas", "mass", "pres", "phips", "vp")
        profiles = np.column_stack([read(k, (ns,)) for k in keys])
        radial_dim = nc.variables["vp"].dimensions
        for key in keys[:-1]:
            _check(nc.variables[key].dimensions == radial_dim,
                   f"{key} and vp must share a radial dimension")
        for channel, name in enumerate(("rmnc", "zmns", "gmnc")):
            ordinary_field = channel < 2
            mode_dim = nc.variables["xm" if ordinary_field else "xm_nyq"].dimensions
            field = read(name, (ns, count if ordinary_field else size))
            _check(radial_dim != mode_dim and nc.variables[name].dimensions == radial_dim + mode_dim,
                   f"{name}: expected radius then Fourier mode")
            if ordinary_field:
                rzj[:, slots, channel] = field
            else:
                rzj[:, :, channel] = field
        profiles[:, 2] *= MU0
        profiles[:, 3] *= -1
        _check(rzj[-1, index[0, 0], 0] > 0 and rzj[-1, index[1, 0], 1] != 0.,
               "singular EQINVM edge geometry")
        volume = _mesh(rzj[:, :, 2], profiles, index[0, 0], signgs=signgs)
        reference = read("volume_p").item()
        _check(reference > 0, "volume_p must be positive")
        error = abs(volume - reference) / reference
        _check(error <= 1e-5, f"vp/volume_p mismatch ({error:.3g}); check radial resolution")
    return (_Data(floats, ints, np.array(nyquist), rzj, profiles),
            dict(nfp=nfp, ns=ns, mnmax=size, volume=volume,
                 max_m=max(m for m, n in nyquist), max_abs_n=max(abs(n) for m, n in nyquist)//nfp,
                 volume_p=reference, volume_relative_error=error, ordinary_modes=count,
                 missing_counters=omitted, wout_version=schema))


def _field(x, width=22, precision=14):
    # Fortran Ew.d omits E for three-digit exponents.
    number = f"{x:.{precision}E}"
    if len(number.rsplit("E", 1)[1]) == 4:
        number = number.replace("E", "")
    _check(len(number) <= width, "fort.18 real field overflow")
    return number.rjust(width)


def _write(path, data):
    _check(all(-999 <= k <= 9999 for k in data.integers), "fort.18 I4 header overflow")
    def line(row):
        return " " + "".join(map(_field, row)) + "\n"

    wb, *rest = data.floats
    head = " " + _field(wb, 22, 12) + " " + "".join(_field(x, 12, 5) for x in rest)
    head += "".join(f"{i:4d}" for i in data.integers[:-1]) + "0\n"
    prefix = [line(mode)[:-1] for mode in data.modes]
    aux = [line((1., 1., 0., 0.) if m == n == 0 else (0.,) * 4) for m, n in data.modes]
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write(head)
        for surface in data.rzj:
            for start, fields, extra in zip(prefix, surface, aux):
                f.write(start + "".join(map(_field, fields)) + "\n" + extra)
        f.writelines(map(line, data.profiles))


def _number(field):
    field = field.replace("D", "E").replace("d", "E")
    if "E" not in field and "e" not in field:
        field = re.sub(r"(?<=\d)([+-]\d{3})$", r"E\1", field)
    return float(field)


def _verify(path, expected=None, *, capture=None):
    """Fixed-column readback including auxiliary records and exact EOF."""
    with path.open("r", encoding="ascii") as f:
        def record(length):
            s = f.readline(length + 2).rstrip("\n")
            _check(len(s) == length, f"bad or missing fort.18 record (width {length})")
            return s

        def row(length):
            s = record(1 + 22 * length)
            return [_number(s[i:i+22]) for i in range(1, len(s), 22)]

        h = record(93)
        floats = [_number(h[1:23])] + [_number(h[i:i+12]) for i in (24, 36, 48)]
        ints = [int(h[i:i+4]) for i in range(60, 92, 4)] + [int(h[-1])]
        size, ns = ints[:2]
        _check(np.isfinite(floats).all() and 1e-4 <= floats[2] <= 1. and floats[3] == 0.,
               "invalid or helical fort.18 header")
        nfp = round(1 / floats[2])
        _check(abs(nfp * floats[2] - 1) <= 6e-6, "invalid inverse period")
        _check(5 <= ns <= 997 and 1 <= size <= 37 * 61, "invalid fort.18 dimensions")
        if expected is not None:
            _check(tuple(ints) == expected.integers and np.allclose(
                floats, expected.floats, rtol=[6e-13, 6e-6, 6e-6, 0.], atol=0.),
                "fort.18 header verification failed")
        jac = np.empty((ns, size))
        if capture is not None:
            capture.coefficients = np.empty((ns, size, 7))
        for j in range(ns):
            values = np.array([row(5) + row(4) for _ in range(size)])
            _check(np.isfinite(values).all(), "non-finite fort.18 record")
            if j == 0:
                modes = values[:, :2].copy()
                pairs = _modes(modes, nfp)
                zero = pairs.index((0, 0))
                aux = np.zeros((size, 4))
                aux[zero, :2] = 1.
            _check(np.array_equal(modes, values[:, :2]), "mode order changed across surfaces")
            jac[j] = values[:, 4]
            if capture is not None:
                capture.coefficients[j] = values[:, 2:]
            if expected is not None:
                _check(np.array_equal(modes, expected.modes) and np.array_equal(aux, values[:, 5:])
                       and np.allclose(values[:, 2:5], expected.rzj[j], atol=0., rtol=1e-14),
                       f"fort.18 verification failed on surface {j}")
        _check(values[zero, 2] > 0 and values[pairs.index((1, 0)), 3] != 0.,
               "singular EQINVM edge geometry")
        profiles = np.array([row(5) for _ in range(ns)])
        _check(not f.read(1), "extra data after fort.18 profiles")
        if expected is not None:
            _check(np.allclose(profiles, expected.profiles, atol=0., rtol=1e-14),
                   "fort.18 profile verification failed")
        volume = _mesh(jac, profiles, zero)
        if capture is not None:
            capture.modes = np.array(pairs)
            capture.profiles = profiles
            capture.gamma, capture.inverse_period, capture.alpha = floats[1:]
    return dict(nfp=nfp, ns=ns, mnmax=size, max_m=max(m for m, n in pairs),
                max_abs_n=max(abs(n) for m, n in pairs) // nfp, volume=volume,
                records=1 + ns * (2 * size + 1), sha256=_hash(path))


def _export_desc(source, path, options):
    try:
        import desc
        from desc.equilibrium import EquilibriaFamily, Equilibrium
        from desc.io import load
        from desc.vmec import VMECIO
    except ImportError as exc:
        raise ImportError("DESC export requires desc-opt and its VMECIO dependencies") from exc
    eq = load(str(source), file_format="hdf5")
    family = isinstance(eq, EquilibriaFamily)
    if family:
        eq = eq[-1]
    _check(isinstance(eq, Equilibrium) and eq.sym, "expected symmetric DESC equilibrium")
    _check(getattr(eq, "anisotropy", None) is None, "anisotropic DESC export unsupported")
    ns = options.get("surfaces") or 128
    m = options.get("mpol") or int(eq.M) + 4
    n = options.get("ntor") or (int(eq.N) + 2 if eq.N else 0)
    _check(5 <= ns <= 997 and eq.M <= m <= 36 and eq.N <= n <= 30
           and (eq.N or n == 0), "DESC export must cover geometry and fit EQINVM limits")
    # Match desc.external.terpsichore's gauge at phi=0. A pi *shift* is not
    # a reversal of handedness: it changes all odd-m R,Z,lambda coefficients
    # together, but not the transform or helicity. The input is never saved.
    from desc.compat import flip_theta
    from desc.grid import LinearGrid

    def radius(rho):
        grid = LinearGrid(rho=rho, M=0, N=0)
        return float(eq.compute("R", grid=grid)["R"][0])

    axis = radius(0.)
    shifted = radius(1.) <= axis
    if shifted:
        eq = flip_theta(eq)
        _check(radius(1.) > axis, "cannot identify DESC outboard midplane at phi=0")
    VMECIO.save(eq, str(path), surfs=ns, M_nyq=m, N_nyq=n if eq.N else None,
                M_grid=max(m, int(eq.M_grid)), N_grid=max(n, int(eq.N_grid)), verbose=0)
    return dict(desc_version=desc.__version__, family_last=family, wout_sha256=_hash(path),
                theta_shift_pi=shifted, M_nyq=m, N_nyq=n)


def _isolated_desc(source, exported, settings):
    """Keep JAX's thread pools and HDF5 runtime out of the solver process."""
    import json
    import os
    import subprocess
    import sys

    payload = dict(source=str(source.resolve()), output=str(exported.resolve()),
                   settings={k: settings.get(k, 0) for k in ("surfaces","mpol","ntor")})
    env = dict(os.environ, JAX_PLATFORMS="cpu", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    process = subprocess.run([sys.executable, "-X", "faulthandler", "-m",
                              "terpsichore.desc_export"], env=env, text=True,
                             input=json.dumps(payload))
    if process.returncode:
        raise RuntimeError(f"DESC export failed ({process.returncode}); see worker diagnostics")
    return json.loads(exported.with_suffix(".json").read_text())


@dataclass
class Equilibrium:
    """Numerical EQINVM input; no intermediate formatted file required."""
    info: dict
    modes: np.ndarray
    coefficients: np.ndarray
    profiles: np.ndarray
    gamma: float
    inverse_period: float
    alpha: float


def read_legacy(path):
    """Read a pre-existing EQINVM equilibrium once, without copying it."""
    from types import SimpleNamespace
    data = SimpleNamespace()
    info = _verify(Path(path), capture=data)
    info.update(format="fort18", source_sha256=info["sha256"], transfer="legacy")
    return Equilibrium(info=info, **vars(data))


def _load_arrays(source, settings, tmp, meta):
    if settings["format"] == "desc":
        exported = tmp / "desc_wout.nc"
        meta.update(_isolated_desc(source, exported, settings))
        source = exported
    if settings["format"] == "vmec852":
        from .vmec852 import read_vmec852
        raw, checks = read_vmec852(source)
    else:
        raw, checks = _read_wout(source)
    meta.update(checks)
    return raw


def load_equilibrium(settings, workdir):
    """Load VMEC arrays at native precision or use DESC's temporary VMEC export."""
    source = Path(settings["path"])
    kind = settings["format"]
    if kind == "fort18":
        return read_legacy(source)
    _check(kind in ("vmec", "vmec852", "desc"), "unknown equilibrium format")
    meta = dict(format=kind, source_sha256=_hash(source), transfer="memory")
    if kind == "desc":
        with TemporaryDirectory(dir=workdir, prefix=".desc-") as tmp:
            raw = _load_arrays(source, settings, Path(tmp), meta)
    else:
        raw = _load_arrays(source, settings, None, meta)
    coeff = np.zeros((*raw.rzj.shape[:2], 7), dtype=np.float64)
    coeff[:, :, :3] = raw.rzj
    # Isotropic pressure: sigma=tau=1 on all surfaces, hot terms zero.
    zero = np.all(raw.modes == 0, axis=1)
    coeff[:, zero, 3:5] = 1.
    return Equilibrium(meta, raw.modes, coeff, raw.profiles, *raw.floats[1:])


def prepare_equilibrium(settings: dict, destination: Path) -> dict:
    """Install a verified fort.18 in the run directory; return JSON-safe diagnostics.

    For DESC pass a trusted Equilibrium/EquilibriaFamily HDF5 result, not pickle.
    VMECIO performs the handedness conversion; never flip iota or xn again.
    """
    source, target = Path(settings["path"]), Path(destination)
    kind = settings["format"]
    _check(kind in ("vmec", "vmec852", "desc", "fort18"), "unknown equilibrium format")
    if target.is_dir():
        target = target / "fort.18"
    _check(source.is_file(), f"missing equilibrium: {source}")
    if source.resolve() == target.resolve():
        _check(kind == "fort18", "equilibrium output would overwrite source")
        return dict(format=kind, source_sha256=_hash(source), **_verify(source))
    target.parent.mkdir(parents=True, exist_ok=True)
    metadata = dict(format=kind, source_sha256=_hash(source))
    with TemporaryDirectory(dir=target.parent, prefix=".equilibrium-") as tmp:
        staged = Path(tmp) / "fort.18"
        data = None
        if kind == "fort18":
            shutil.copyfile(source, staged)
        else:
            if kind == "desc":
                wout = target.parent / "desc_wout.nc"
                _check(not wout.exists() and wout != target, "use a fresh DESC run directory")
                exported = Path(tmp) / wout.name
            data = _load_arrays(source, settings, Path(tmp), metadata)
            _write(staged, data)
        metadata.update(_verify(staged, data))
        if kind == "desc":
            exported.replace(wout)
        staged.replace(target)
    return metadata

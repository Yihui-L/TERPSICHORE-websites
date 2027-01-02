"""Optional independent fixed-boundary regression, not a stability benchmark.

TERPS_VARIANTS_DIR must contain modules-QAS3/fort.18 and check-QAS3/config.toml.
Run with pytest -s to see per-field and per-block errors. The external build
is used only as a reference, never to obtain the Python solver's own fields.
"""
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import pytest

from terpsichore.boozer import map_equilibrium
from terpsichore.config import load_config, write_input
from terpsichore.elements import assemble
from terpsichore.fourier import (Projection, coefficients, parvec_coefficients,
                                read_fields, stability_basis)
from terpsichore.matrix import load_matrix
from terpsichore.reconstruct import reconstruct


def _native_fields(vacuum):
    """One plasma cell, optional vacuum; native_export/geometry.py stream order."""
    n = 1 + int(vacuum)
    header = struct.pack("<8s7i3d", b"TERPSF02", 1, n, 8, 3, 1, 2, 0, -.01, 4., -1.)
    modes = struct.pack("<4i", 1, 2, -1, 1)
    profiles = [.5, 0., 0., 1.] + ([1.1] if vacuum else [])
    profiles += [.4, 1., 1., .4] + ([1., .4] if vacuum else [])
    profiles += [1., 0., 0., 0., 0., 0., -.5]
    plasma = np.random.default_rng(16).uniform(.5, 1., (10, 24))
    plasma[0] *= -1
    metric = np.ones((3, n, 24))
    arrays = [profiles, plasma, metric, np.ones(24)]
    if vacuum:
        arrays.append(np.ones((3, 24)))
    return header + modes + b"".join(np.asarray(a, dtype="<f8").tobytes() for a in arrays)


@pytest.mark.parametrize("vacuum", [False, True])
def test_streamed_integrals(tmp_path, vacuum):
    path = tmp_path / "fields.bin"
    path.write_bytes(_native_fields(vacuum))
    f = read_fields(path)
    with np.errstate(all="ignore"):
        original = np.geterr()
        full, diagnostic = coefficients(f), parvec_coefficients(f)
        plasma = next(full)
        assert np.geterr() == original
        reduced = next(diagnostic)
        assert np.geterr() == original
        for j in (7, 8, 10):
            np.testing.assert_array_equal(reduced[j], plasma[j])
        assert next(diagnostic, None) is None
        if vacuum:
            assert next(full)[1].shape == (2, 2)
            assert np.geterr() == original
        assert next(full, None) is None


def test_invalid_native_fields(tmp_path):
    path = tmp_path / "fields.bin"
    data = _native_fields(True)
    for raw, message in ((data[:20], "header"), (data[:-1], "size"),
                         (data[:-8] + struct.pack("<d", np.nan), "nonfinite")):
        path.write_bytes(raw)
        with pytest.raises(ValueError, match=message):
            read_fields(path)


@pytest.mark.parametrize("par", [-1., 1.])
@pytest.mark.parametrize("sine", [False, True])
def test_projection_direct_sum(par, sine):
    """Against all three explicit periods, retaining signed n and aliased bins."""
    f = SimpleNamespace(nj=7, nk=6, nper=3, m=np.array([0, 1, 3, 4, 9]),
                        n=np.array([1, -1, -4, 8, -2]), cospar=par)
    values = np.random.default_rng(617).normal(size=f.nj*f.nk)
    pol = 2*np.pi*np.tile(np.arange(f.nj), f.nk*f.nper)/f.nj
    tor = 2*np.pi*np.repeat(np.arange(f.nk*f.nper), f.nj)/(f.nk*f.nper)
    phase = f.m[:, None]*pol - f.n[:, None]*tor
    trig = np.sin if sine else np.cos
    delta = trig(phase[:, None]-phase)
    total = trig(phase[:, None]+phase)
    projection = Projection(f)
    for sign in (-1, 1):
        direct = ((delta+sign*par*total)*np.tile(values, f.nper)).mean(axis=-1)
        np.testing.assert_allclose(projection(values, sign, sine), direct, atol=5.e-15)


def _scaled(a, b):
    # Zero-via-symmetry terms (e.g. the sine projection of an even function)
    # are checked in absolute units instead of dividing by roundoff.
    assert a.shape == b.shape
    return float(np.max(np.abs(a-b)) / max(1., np.max(np.abs(b))))


def _blocks(python, native):
    return {name+"."+field: _scaled(getattr(getattr(python, name), field),
                                     getattr(getattr(native, name), field))
            for name in ("W", "K") for field in ("B", "C", "D", "E", "G")}


def _kinetic_probe(k):
    """A negative principal-submatrix eigenvalue disproves K >= 0.

    A positive result here is not a proof of global positive definiteness.
    Test each adjacent (Y_i, X_i+1) plane, skipping the constrained wall.
    """
    b = k.B[1:-1]
    g = k.G[:-1]
    plane = np.concatenate((np.concatenate((k.D[:-1], g), axis=2),
                            np.concatenate((g.swapaxes(1, 2), b), axis=2)), axis=1)
    values = np.linalg.eigvalsh(plane)
    return float(values.min()), float(values.max())


@pytest.mark.skipif(not os.environ.get("TERPS_VARIANTS_DIR"), reason="external QAS3 and native build")
@pytest.mark.parametrize("modelk", [0, 1, 2, 3])
def test_fixed_variants(modelk):
    base = Path(os.environ["TERPS_VARIANTS_DIR"]).resolve()
    exe = Path(__file__).resolve().parents[1] / "build/tpr_ap.x"
    eq = base / "modules-QAS3/fort.18"
    cfg = load_config(base / "check-QAS3/config.toml")
    cfg["grid"]["ivac"] = 0
    cfg["physics"].update(modelk=modelk, qn=.5, parfac=.5 if modelk % 2 else 0.)
    # Preserve the equilibrium, angular grid and mapping. Only the perturbation
    # spectrum is reduced for this auxiliary branch and regularity check.
    cfg["spectrum"].update(mms=4, nsmin=-2, nsmax=2, mpinit=0,
                           displacement=["01111".ljust(56, "0")]*2 + ["0"*56]
                           + ["11111".ljust(56, "0")]*2)
    with TemporaryDirectory(prefix=f"fixed-k{modelk}-", dir=base) as tmp:
        folder = Path(tmp)
        shutil.copyfile(eq, folder/"fort.18")
        control = folder/"terpsichore_input"
        write_input(cfg, control)
        env = dict(os.environ, TERPS_EXPORT="1", TERPS_FIELDS="1",
                   TERPS_IMPORT="0", TERPS_CAPTURE="0")
        with control.open("rb") as inp:
            result = subprocess.run([str(exe)], cwd=folder, env=env, stdin=inp,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    timeout=300)
        assert result.returncode == 0 and (folder/"pencil.bin").is_file(), result.stdout[-3000:]
        ref = load_matrix(folder/"pencil.bin")
        rf = read_fields(folder/"fields.bin")
        isolated = assemble(rf, coefficients(rf))
        assert ref.M == 18 and ref.N == ref.ni and ref.modelk == modelk
        isolated_error = _blocks(isolated, ref)
        f = map_equilibrium(reconstruct(eq, cfg), cfg)
        f.walf = (2*np.pi)**3 * f.fr[-1, f.lmnb0]*f.fbsq[-1, f.lmnb0] / f.volume
        stability_basis(f, cfg)
        fields = {key: _scaled(getattr(f, key), getattr(rf, key)) for key in (
            "s m n ql iota pressure ci cj ftpp fppp cip cjp pp bjac bjacs sigbs "
            "sigmab taub gparp gperp pphotj parjp parkur gssl gstl gssu gspl"
        ).split()}
        for key in ("ftp", "fpp"):
            fields[key] = _scaled(getattr(f, key)[:f.ni], getattr(rf, key))
        full = assemble(f, coefficients(f))
        total_error = _blocks(full, ref)
        low, high = _kinetic_probe(full.K)
        ref_low, ref_high = _kinetic_probe(ref.K)
        negative = low < -1.e-10 * max(1., high)
        def eta_scale(k):
            return float(max(np.max(np.abs(a)) for a in (k.D, k.E, k.G))
                         / max(np.max(np.abs(k.B)), np.finfo(float).tiny))
        eta, native_eta = eta_scale(full.K), eta_scale(ref.K)
        print(json.dumps(dict(modelk=modelk, ivac=0, modes=ref.M, qn=.5,
                              parfac=cfg["physics"]["parfac"], fields=fields,
                              isolated=isolated_error, independent=total_error,
                              kinetic_min_probe=low, native_kinetic_min_probe=ref_low,
                              eta_scale=eta, native_eta_scale=native_eta,
                              negative_kinetic_direction=negative), allow_nan=False))
        assert max(isolated_error.values()) < 1.e-10
        assert max(fields.values()) < 1.e-6
        assert max(total_error.values()) < 1.e-6
        np.testing.assert_allclose(f.walf, rf.walf, rtol=1.e-8)
        assert negative == (ref_low < -1.e-10 * max(1., ref_high))
        assert (eta < 1.e-10) == (native_eta < 1.e-10)
        if modelk < 2:
            assert not negative

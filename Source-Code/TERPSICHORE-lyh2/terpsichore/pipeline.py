"""One fresh directory per calculation. Native code is a reference only."""
import json
from pathlib import Path
import os
import platform
import subprocess
from importlib.metadata import version
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits, threadpool_info

from . import __version__
from .config import load_config, mode_counts, validate_fort18, write_input, write_toml
from .equilibrium import load_equilibrium, prepare_equilibrium
from .reconstruct import reconstruct
from .boozer import map_equilibrium
from .fourier import coefficients, parvec_coefficients, stability_basis
from .elements import assemble
from .parallel_displacement import parallel_displacement
from .solver import solve, evaluate


def _json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False,
                               default=lambda x: x.item()) + "\n")


def prepare(config, out):
    """Explicit export for Fortran interoperability and reference checks."""
    out.mkdir(parents=True, exist_ok=False)
    meta = prepare_equilibrium(config["equilibrium"], out/"fort.18")
    validate_fort18(config, out/"fort.18")
    write_input(config, out/"terpsichore_input")
    write_toml(config, out/"config.toml")
    meta.update(mode_counts(config))
    _json(out/"preparation.json",meta)
    return meta


def mapped_fields(path, cfg):
    f = reconstruct(path,cfg)
    map_equilibrium(f,cfg)
    stability_basis(f,cfg)
    f.walf = (2*np.pi)**3*f.fr[-1,f.lmnb0]*f.fbsq[-1,f.lmnb0]/f.volume
    return f


def _reference(out, options):
    from .matrix import load_matrix
    program = Path(__file__).resolve().parents[1]/"build/tpr_ap.x"
    if not program.exists():
        raise FileNotFoundError("reference requires make in an editable checkout")
    env = dict(os.environ, TERPS_CAPTURE="1", TERPS_EXPORT="1",
               TERPS_FIELDS="0", TERPS_IMPORT="0")
    with (out/"terpsichore_input").open("rb") as src, (out/"solver.log").open("wb") as log:
        subprocess.run([program], cwd=out, env=env, stdin=src, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    p = load_matrix(out/"pencil.bin")
    v = np.fromfile(out/"reference.bin",dtype="<f8")
    return p, [evaluate(p,v,options["residual_tolerance"],normalize=False)]


def _arrays(p, pairs, cfg, f):
    from .config import display_mask
    vec = [t[1] for t in pairs]
    arrays = dict(s=p.s, m=p.m, n=p.n, ql=p.ql, iota=p.iota, pressure=p.pressure,
                  xi=np.stack([p.xi(z) for z in vec]), eta=np.stack([p.eta(z) for z in vec]),
                  xi_half=np.stack([p.xi_half(z) for z in vec]),
                  display_mask=np.stack([display_mask(cfg,p,z) for z in vec]),
                  wpsi=np.stack([t[2] for t in pairs]))
    if f is not None:
        arrays.update(mb=f.mb, nb=f.nb, active_boozer=f.active_boozer, equiv=f.equiv[:-1],
                      equi=f.equi[:p.ni-1], angular_weight_mean=f.angular_weight_mean)
        if f.glm is not None:
            arrays.update(glm=f.glm, glm_valid=f.glm_valid)
        if cfg["runtime"]["postprocess"]:
            rmu = parallel_displacement(f,vec[0],parvec_coefficients(f))
            if rmu is not None:
                arrays.update(rmu=rmu, rmu_regularized=f.rmu_regularized)
                if len(vec) > 1:
                    # Preserve the two-dimensional first-pair field for
                    # existing readers. The resonance mask is pair-independent.
                    arrays["rmu_all"] = np.stack([rmu] + [
                        parallel_displacement(f, z, parvec_coefficients(f)) for z in vec[1:]
                    ])
    return arrays


def run(path, out, *, prepare_only=False, device=None, threads=None, solver=None):
    out = Path(out).resolve()
    cfg = load_config(path, device=device, threads=threads, solver=solver)
    opts = cfg["runtime"]
    started = perf_counter()
    elapsed = {}
    if any(lib["internal_api"]=="openblas" and lib["num_threads"] < opts["threads"]
           for lib in threadpool_info()):
        raise RuntimeError("restart with OPENBLAS_NUM_THREADS >= runtime.threads before importing numpy")
    with threadpool_limits(limits=opts["threads"], user_api="blas"):
        if prepare_only:
            return prepare(cfg,out)
        if opts["solver"] == "reference":
            info = prepare(cfg,out)
        else:
            out.mkdir(parents=True, exist_ok=False)
            data = load_equilibrium(cfg["equilibrium"], out)
            info = dict(data.info, **mode_counts(cfg))
            write_toml(cfg, out/"config.toml")
        t = perf_counter()
        elapsed["prepare_seconds"] = t-started
        notes = []
        f = None
        if opts["solver"] == "reference":
            p, pairs = _reference(out,opts)
            notes.append("PAMERA: random initial vector, native component stop; check residual separately")
            elapsed["reference_seconds"] = perf_counter()-t
        else:
            f = mapped_fields(data,cfg)
            del data
            _json(out/"preparation.json",info)
            t1 = perf_counter()
            elapsed["mapping_seconds"] = t1-t
            p = assemble(f,coefficients(f))
            elapsed["assembly_seconds"] = perf_counter()-t1
            pairs, metrics = solve(p,opts)
            elapsed.update(metrics)
            if metrics.get("independent") is False:
                notes.append("Kinetic Gram matrix is numerically rank deficient; check the Ritz subspace")
            if getattr(f,"wall_min_radius",1.) <= 0:
                notes.append("Nonpositive prescribed wall radius: regression only, not physical validation")
        if p.modelk > 1:
            notes.append("Inherited physical-inertia projection may be degenerate; diagnostic only")
        arrays = _arrays(p,pairs,cfg,f)
        np.savez_compressed(out/"modes.npz",**arrays)
    env = {"python":platform.python_version(), "numpy":np.__version__, "scipy":version("scipy")}
    if opts["device"] != "cpu":
        import warp as wp
        env.update(warp=wp.__version__, target=wp.get_device(
            "cuda" if opts["device"] == "cuda" else "cpu").name)
    elapsed["total_seconds"] = perf_counter()-started
    result = dict(version=__version__, runtime=opts, environment=env, equilibrium=info,
                  ni=p.ni, intervals=p.N, modes=p.M, modelk=p.modelk, shift=p.shift,
                  walf=p.walf, wall_min_radius=getattr(f,"wall_min_radius",None),
                  pairs=[t[0] for t in pairs], timing=elapsed, warnings=notes,
                  arrays=sorted(arrays))
    _json(out/"results.json",result)
    return result

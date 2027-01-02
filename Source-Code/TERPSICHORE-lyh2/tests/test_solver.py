"""Compare hybrid Schur elimination with a full independent dense QZ solve."""
from dataclasses import replace
import os
from pathlib import Path
import numpy as np
import pytest
from scipy.linalg import eigvals

from test_matrix import _synthetic_file
from terpsichore.solver import BlockLU, BlockCholesky, _mass_action, evaluate, solve
from terpsichore.matrix import load_matrix


@pytest.mark.parametrize("vac", [0,2])
def test_inverse_and_arnoldi(tmp_path, vac):
    path = tmp_path/"system"
    _synthetic_file(path, vac)
    p = load_matrix(path)
    rng = np.random.default_rng(41)
    a, b = p.W.as_bsr().toarray(), p.K.as_bsr().toarray()
    fac = BlockLU(p)
    for _ in range(3):
        rhs = rng.normal(size=len(a))
        np.testing.assert_allclose(fac.solve(rhs), np.linalg.solve(a-p.shift*b,rhs),
                                   rtol=1e-11,atol=1e-12)
    roots = eigvals(a,b)
    expect = sorted(roots[np.isfinite(roots)].real,key=lambda x:abs(x-p.shift))[:2]
    opts = dict(device="cpu",residual_tolerance=1e-8,max_iterations=200,
                krylov_dimension=13,eigenpairs=2)
    result, meta = solve(p,opts)
    assert meta["factorization"] == "BlockLU" and meta["krylov_method"] == "Arnoldi"
    assert meta["applications"] > 0 and meta["independent"]
    for (report,z,wpsi), value in zip(result,expect):
        assert report["accepted"]
        assert report["eigenvalue"] == pytest.approx(value,rel=1e-10)
        assert not evaluate(replace(p,modelk=3),z,1e-7)[0]["accepted"]
        assert not evaluate(p,z+rng.normal(size=z.size)*np.r_[np.zeros(2),np.ones(len(a)-4),
                                                           np.zeros(2)]*.01,1e-10)[0]["accepted"]


@pytest.mark.parametrize("vac", [0, 2])
def test_symmetric_transform(tmp_path, vac):
    path = tmp_path/"system"
    _synthetic_file(path, vac)
    p = load_matrix(path)
    # Make W positive definite, including the massless vacuum subspace.
    w = replace(p.W, B=p.W.B.copy(), D=p.W.D.copy())
    p = replace(p, W=w, K=replace(p.K, C=p.K.C.copy(), E=p.K.E.copy()),
                element_diagonals=p.element_diagonals.copy())
    w.B[1:-1] += 80*np.eye(p.M)
    w.D[:] += 80*np.eye(p.M)
    p.element_diagonals[:, :, (0, 2)] += 40
    p.K.C[1] = [[.05, -.03], [.02, .04]]
    a, b = w.as_bsr().toarray(), p.K.as_bsr().toarray()
    np.testing.assert_array_equal(b, p.K.as_bsr(compact=True).toarray())
    fac = BlockCholesky(p)
    x, y = np.random.default_rng(11).normal(size=(2, p.size))
    np.testing.assert_allclose(fac.forward(x) @ y, x @ fac.backward(y), atol=1.e-14)
    np.testing.assert_allclose(fac.solve(x), np.linalg.solve(a-p.shift*b,x), atol=1.e-14)
    np.testing.assert_allclose(_mass_action(p)(x), b@x, atol=1.e-14)
    opts = dict(device="cpu", residual_tolerance=1e-8, max_iterations=200,
                krylov_dimension=13, eigenpairs=2)
    result, meta = solve(p, opts)
    assert meta["krylov_method"] == "Lanczos"
    roots = eigvals(a,b)
    expect = sorted(roots[np.isfinite(roots)].real,key=lambda v:abs(v-p.shift))[:2]
    for (report,z,_), value in zip(result,expect):
        assert report["accepted"]
        assert report["eigenvalue"] == pytest.approx(value,rel=1.e-12)
        np.testing.assert_allclose(a@z, value*(b@z), atol=1.e-10)
    p.K.E[1,1,0] = .03
    np.testing.assert_allclose(_mass_action(p)(x), p.K.as_bsr()@x, atol=1.e-14)


def test_warp_form(tmp_path):
    wp = pytest.importorskip("warp")
    from terpsichore.warp_ops import WarpForm
    path = tmp_path/"system"
    _synthetic_file(path, 1)
    p = load_matrix(path)
    rng = np.random.default_rng(82)
    for target in ["warp-cpu"] + (["cuda"] if wp.is_cuda_available() else []):
        for form in (p.W,p.K):
            device = WarpForm(form, target)
            for _ in range(3):
                z = rng.normal(size=p.size)
                np.testing.assert_allclose(device(z), form.matvec(z),atol=1.e-13)


def test_kinetic_rank_and_real_vectors(tmp_path):
    from terpsichore.solver import _check_independence
    path = tmp_path/"system"
    _synthetic_file(path, 2)
    p = load_matrix(path)
    v, w = np.eye(p.size)[p.M:p.M+2]
    for bad in (v.astype(complex)+1j*w, v[:-1], v[:, None], np.full(p.size, np.nan)):
        with pytest.raises(ValueError):
            evaluate(p, bad, 1.e-7)
    with pytest.raises(ValueError, match="fewer eigenpairs"):
        solve(p, dict(device="cpu", eigenpairs=2*p.ni*p.M+1))
    def pair(x):
        return dict(wk=x @ p.K.matvec(x), accepted=True, eigenvalue=1.), x, None
    assert _check_independence(p, [pair(v), pair(w)])["independent"]
    pairs = [pair(v), pair(w), pair(v-w)]
    assert not _check_independence(p, pairs)["independent"]
    assert not any(r["accepted"] for r, _, _ in pairs)
    pairs = [pair(v), pair(-v), (dict(wk=-1., accepted=False), w, None)]
    assert not _check_independence(p, pairs)["independent"]
    assert not any(r["accepted"] for r, _, _ in pairs)
    assert evaluate(p, v, 1.e-7)[0]["dominant_mn"] is None


@pytest.mark.skipif(not os.getenv("TERPS_QAS3_DIR"), reason="optional formatted QAS3 equilibrium")
def test_two_pairs_end_to_end(tmp_path):
    from terpsichore.config import load_config, write_toml
    from terpsichore.pipeline import run
    cfg = load_config(Path(__file__).resolve().parents[1]/"examples/qas3.toml")
    cfg["equilibrium"]["path"] = str(Path(os.environ["TERPS_QAS3_DIR"]).resolve() /
                                     "wout_QAS3_fx_cur75_bench.txt")
    cfg["runtime"].update(eigenpairs=2, threads=1, device="cpu", postprocess=True)
    write_toml(cfg, tmp_path/"two.toml")
    out = tmp_path/"output"
    r = run(tmp_path/"two.toml", out)
    assert len(r["pairs"]) == 2 and all(pair["accepted"] for pair in r["pairs"])
    assert r["timing"]["independent"] and not (out/"fort.18").exists()
    assert r["wall_min_radius"] < 0 and r["warnings"]
    with np.load(out/"modes.npz") as data:
        assert data["rmu_all"].shape == (2, r["ni"], r["modes"])
        np.testing.assert_array_equal(data["rmu_all"][0], data["rmu"])
        assert np.isfinite(data["rmu_all"]).all()
        assert not np.array_equal(data["rmu_all"][0], data["rmu_all"][1])

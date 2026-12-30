"""Compare hybrid Schur elimination with a full independent dense QZ solve."""
from dataclasses import replace
import numpy as np
import pytest
from scipy.linalg import eigvals

from test_matrix import _synthetic_file
from terpsichore.solver import BlockLU, evaluate, solve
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
    assert meta["applications"] > 0
    for (report,z,wpsi), value in zip(result,expect):
        assert report["accepted"]
        assert report["eigenvalue"] == pytest.approx(value,rel=1e-10)
        assert not evaluate(replace(p,modelk=3),z,1e-7)[0]["accepted"]
        assert not evaluate(p,z+rng.normal(size=z.size)*np.r_[np.zeros(2),np.ones(len(a)-4),
                                                           np.zeros(2)]*.01,1e-10)[0]["accepted"]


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

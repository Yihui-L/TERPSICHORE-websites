"""Run in an EX-* folder containing cpu, cuda and their second-run summaries."""
import json
from pathlib import Path
from statistics import mean

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

summary, arrays = {}, {}
source_hashes = set()
for device in ("cpu", "cuda"):
    root = Path(device)
    runs = [json.loads((root / file).read_text()) for file in ("results.json", "repeat.json")]
    a = np.load(root / "modes.npz", allow_pickle=False)
    arrays[device] = a
    for r in runs:
        assert r["runtime"]["device"] == device and r["runtime"]["threads"] == 1
        assert r["pairs"][0]["accepted"] and r["pairs"][0]["cell_agreement"]
        source_hashes.add(r["equilibrium"]["source_sha256"])
    pair = runs[0]["pairs"][0]
    ni = runs[0]["ni"]
    cells = ni * np.diff(a["s"]) * a["wpsi"][0]
    np.testing.assert_allclose(cells.sum(), pair["wp_cells"], rtol=1e-8, atol=1e-16)
    times = [r["timing"]["total_seconds"] for r in runs]
    summary[device] = dict(eigenvalue=pair["eigenvalue"], residual=pair["residual"],
        dominant_mn=pair["dominant_mn"], growth=pair["growth"], wp_plasma=cells[:ni].sum(),
        wp_exterior=cells[ni:].sum(), seconds=times, mean_seconds=mean(times),
        repeat_delta=abs(runs[1]["pairs"][0]["eigenvalue"]/pair["eigenvalue"]-1))
assert len(source_hashes) == 1, "different input equilibria across runs"
summary["source_sha256"] = source_hashes.pop()
summary["timer"] = "internal total_seconds; external process wall times are in matched.json"
for key in ("s","m","n","ql"):
    np.testing.assert_array_equal(arrays["cpu"][key], arrays["cuda"][key])
for key in ("xi_half", "eta"):
    u, v = (arrays[d][key][0].ravel() for d in ("cpu","cuda"))
    summary[key+"_abs_cosine"] = abs(u@v)/(np.linalg.norm(u)*np.linalg.norm(v))
summary["relative_difference"] = abs(summary["cuda"]["eigenvalue"]/summary["cpu"]["eigenvalue"]-1)
summary["mean_time_ratio"] = summary["cpu"]["mean_seconds"]/summary["cuda"]["mean_seconds"]
Path("comparison.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary))
a = arrays["cpu"]
fig, ax = plt.subplots(1, 2, figsize=(10.8, 3.6), layout="constrained")
s = a["s"]
sh = ((s[1:] + s[:-1]) / 2)[:ni]
xi = a["xi_half"][0]
rank = np.argsort(np.max(abs(xi),axis=0))[::-1][:5]
for k, color in zip(rank, ["#125983","#bd5422","#288066","#8b4691","#606670"]):
    ax[0].plot(sh, xi[:,k]/np.max(abs(xi)), color=color, lw=1.8,
               label=f"({a['m'][k]}, {a['n'][k]})")
ax[0].legend(frameon=False, fontsize=8, ncol=2)
ax[0].set(xlabel="Normalized flux s",ylabel="Radial displacement / global peak",
          title="A    Leading Fourier components",xlim=(0,1))
ax[1].step(s, np.r_[0, np.cumsum(ni*np.diff(s)*a["wpsi"][0])], where="post", color="#125983",lw=1.8)
ax[1].axvline(s[ni], ls="--", color="#bd5422", lw=1)
ax[1].axvspan(s[ni],s[-1], color="#bd5422", alpha=.08)
ax[1].set(xlabel="Radial mesh coordinate", ylabel="Cumulative potential energy",
          title="B    Cell contributions to the energy",xlim=(0,s[-1]))
for panel in ax:
    panel.spines[["top","right"]].set_visible(False)
    panel.grid(axis="y",alpha=.2)
    panel.axhline(0,color="#6e8491",lw=.6)
fig.savefig("mode.png",dpi=180)

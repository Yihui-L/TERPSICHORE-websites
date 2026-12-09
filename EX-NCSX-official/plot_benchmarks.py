#!/usr/bin/env python3
"""Publication assets drawn directly from the extracted native diagnostics."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("case", type=Path)
a = p.parse_args()
case = a.case
d = json.loads((case / "comparison.json").read_text())
r = json.loads((case / "diagnostics.json").read_text())
out = case / "figures"
out.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                     "axes.labelsize": 11, "figure.dpi": 130,
                     "savefig.dpi": 190, "axes.grid": True, "grid.alpha": .18})

def save(fig, name):
    for suffix in ("png", "svg"):
        fig.savefig(out / (name + "." + suffix), bbox_inches="tight", facecolor="white")
    plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.2), constrained_layout=True)
for i, (key, label) in enumerate((("rayleigh_quotient", "Rayleigh"),
                                  ("normalization_eigenvalue", "Normalization"), ("wp_wk", "WP / WK"))):
    axes[0].scatter(d["reference"][key], i - .08, c="#777777", marker="s", label="Official reference" if i == 0 else None)
    axes[0].scatter(d["current"][key], i + .08, c="#2980b9", marker="o", label="Current lyh1" if i == 0 else None)
axes[0].set_yticks(range(3), ["Rayleigh", "Normalization", "WP / WK"])
axes[0].set_xscale("symlog", linthresh=1e-7)
eigenvalues = [d[source][key] for source in ("reference", "current") for key in ("rayleigh_quotient", "normalization_eigenvalue", "wp_wk")]
if max(eigenvalues) < 0:
    axes[0].set_xlim(min(eigenvalues) * 1.25, 0)
axes[0].set_xlabel("Signed native eigenvalue (symlog scale)")
axes[0].set_title("Eigenvalue estimates")
axes[0].legend(loc="center left", bbox_to_anchor=(0, .75), fontsize=9)
barx = np.arange(2)
axes[1].bar(barx - .17, [d["reference"]["nonconverged_x"], d["reference"]["nonconverged_y"]], .34, color="#777777", label="Reference")
axes[1].bar(barx + .17, [d["current"]["nonconverged_x"], d["current"]["nonconverged_y"]], .34, color="#2980b9", label="lyh1")
axes[1].set_xticks(barx, ["X components", "Y components"])
axes[1].set_ylabel("Non-converged component count")
axes[1].set_title("Native iteration report")
axes[1].set_ylim(0, max(1, max(d[s][k] for s in ("reference", "current") for k in ("nonconverged_x", "nonconverged_y")) * 1.15))
for j, source in enumerate(("reference", "current")):
    for k, field in enumerate(("nonconverged_x", "nonconverged_y")):
        value = d[source][field]
        axes[1].text(k + (j - .5) * .34, value, str(value), ha="center", va="bottom", fontsize=9)
axes[1].legend(fontsize=9)
for j, (data, label) in enumerate(((d["reference"], "Reference"), (d["current"], "lyh1"))):
    axes[2].bar(j, data["plasma_volume_m3"], color=["#777777", "#2980b9"][j], width=.5)
    axes[2].text(j, data["plasma_volume_m3"], f'{data["plasma_volume_m3"]:.7g}', ha="center", va="bottom")
axes[2].set_xticks([0, 1], ["Reference", "lyh1"])
axes[2].set_ylim(0, max(d["reference"]["plasma_volume_m3"], d["current"]["plasma_volume_m3"]) * 1.18)
axes[2].set_ylabel("Plasma volume [m$^3$]")
axes[2].set_title("Reconstructed volume")
fig.suptitle(f'{d["case"]}: published input vs current TERPSICHORE-lyh1', fontsize=13)
save(fig, "reference_comparison")

fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), constrained_layout=True)
rows = r["radial_table"][:r["ni"]]
s = [x["s_half"] for x in rows]
axes[0, 0].plot(s, [x["q"] for x in rows], color="#2980b9", label="Current lyh1")
refrows = r.get("reference_radial_table", [])[:r["ni"]]
if refrows:
    axes[0, 0].plot([x["s_half"] for x in refrows], [x["q"] for x in refrows], color="#777777", linestyle="--", label="Official reference")
axes[0, 0].legend(fontsize=9)
axes[0, 0].set_ylabel("q = 1 / iota")
axes[0, 0].set_title("Reconstructed safety factor")
axes[0, 1].plot(s, [x["mercier_ko_standard"] for x in rows], color="#2980b9", label="KO standard (native)")
axes[0, 1].plot(s, [x["mercier_noninter_standard"] for x in rows], color="#bf4c37", linestyle="--", label="Non-interacting standard")
if refrows:
    axes[0, 1].plot([x["s_half"] for x in refrows], [x["mercier_ko_standard"] for x in refrows], color="#777777", linestyle=":", label="Reference KO standard")
axes[0, 1].axhline(0, color="black", lw=.6)
axes[0, 1].set_ylabel("Native diagnostic value")
axes[0, 1].set_title("Mercier diagnostic (native normalization)")
axes[0, 1].legend(fontsize=9)
curves = r.get("eigenfunctions", [])
scalex = max((abs(x) for c in curves for x in c["xi_raw_plasma"]), default=1)
scaleeta = max((abs(x) for c in curves for x in c["eta_raw_plasma"]), default=1)
for c in curves:
    label = f'({c["m"]},{c["n"]})'
    axes[1, 0].plot(c["s_nodes_plasma"], np.asarray(c["xi_raw_plasma"]) / scalex, label=label)
    axes[1, 1].plot(c["s_half_plasma"], np.asarray(c["eta_raw_plasma"]) / scaleeta, label=label)
axes[1, 0].set_title("Raw Xi harmonics: one shared normalization")
axes[1, 1].set_title("Raw Eta harmonics: one shared normalization")
axes[1, 0].set_ylabel("Xi / max|Xi| over plotted harmonics")
axes[1, 1].set_ylabel("Eta / max|Eta| over plotted harmonics")
for ax in axes.flat:
    ax.set_xlabel("Normalized toroidal flux s (plasma only)")
    ax.set_xlim(0, 1)
for ax in axes[1]:
    ax.legend(ncol=2, fontsize=9)
fig.suptitle(f'{d["case"]}: current lyh1 radial diagnostics', fontsize=13)
save(fig, "radial_structure")

hs = r["harmonics"][:12]
fig, ax = plt.subplots(figsize=(12, 4.8), constrained_layout=True)
x = np.arange(len(hs))
ax.bar(x - .18, [h["ximax"] for h in hs], .36, label="XIMAX", color="#2980b9")
ax.bar(x + .18, [h["etamax"] for h in hs], .36, label="ETAMAX", color="#bf4c37")
ax.set_xticks(x, [f'({h["m"]},{h["n"]})' for h in hs], rotation=45)
ax.set_yscale("log")
ax.set_xlabel("Dominant Fourier harmonic (m,n), ordered by XIMAX")
ax.set_ylabel("Native eigenvector amplitude (arbitrary normalization)")
ax.set_title(f'{d["case"]}: current lyh1 harmonic content')
ax.legend()
save(fig, "harmonics")
print(out)

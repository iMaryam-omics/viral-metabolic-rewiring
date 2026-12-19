"""
Step 4 - Figures.

fig1_subsystem_heatmap.png : metabolic subsystems x contrasts, shaded by the
    shift of the subsystem relative to the rest of the transcriptome.
    Significant cells (FDR 5%) are marked. The interferon-beta column is the
    non-viral control.
fig2_shared_core.png       : the subsystems that move in the same direction in
    the largest number of infections.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path("results/figures")
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8, "figure.dpi": 160,
                     "savefig.bbox": "tight", "axes.linewidth": 0.6})

scores = pd.read_csv("results/subsystem_scores.tsv", sep="\t")
shift = scores.pivot(index="subsystem", columns="contrast", values="shift")
padj = scores.pivot(index="subsystem", columns="contrast", values="padj")

# contrast order: viruses by family, interferon control last
order = ["NHBE_SARS-CoV-2", "A549_SARS-CoV-2", "A549_SARS-CoV-2_hiMOI",
         "A549-ACE2_SARS-CoV-2", "Calu3_SARS-CoV-2", "A549_RSV",
         "A549_RSV_rep", "A549_HPIV3", "A549_IAV", "NHBE_IAV",
         "NHBE_IAV-dNS1", "NHBE_IFNB_12h"]
order = [c for c in order if c in shift.columns]
shift, padj = shift[order], padj[order]

sig = padj < 0.05
keep = sig.sum(axis=1) >= 2
S, P = shift.loc[keep], sig.loc[keep]
S = S.loc[S.mean(axis=1).sort_values().index]
P = P.loc[S.index]

# ---- figure 1 : heatmap -------------------------------------------------
v = float(np.nanmax(np.abs(S.to_numpy())))
fig, ax = plt.subplots(figsize=(6.4, 0.17 * len(S) + 1.9))
im = ax.imshow(S.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")

for i in range(S.shape[0]):
    for j in range(S.shape[1]):
        if P.iat[i, j]:
            ax.text(j, i, "\u00b7", ha="center", va="center",
                    color="white", fontsize=9, fontweight="bold")

ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
ax.set_yticks(range(len(S)))
ax.set_yticklabels(S.index, fontsize=6.5)
ax.axvline(len(order) - 1.5, color="black", lw=1.1)
ax.set_title("Metabolic subsystems shift together across unrelated viruses\n"
             "(dot = FDR < 5%;  last column = interferon-beta, no infection)",
             fontsize=8.5, pad=8)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cb.set_label("median log2FC of subsystem minus background", fontsize=7)
cb.ax.tick_params(labelsize=6.5)
fig.savefig(OUT / "fig1_subsystem_heatmap.png")
plt.close(fig)

# ---- figure 2 : shared core --------------------------------------------
viral = [c for c in order if "IFNB" not in c]
down = (sig[viral] & (shift[viral] < 0)).sum(axis=1).sort_values(ascending=False)
top = down.head(14).iloc[::-1]

fig, ax = plt.subplots(figsize=(5.2, 0.26 * len(top) + 1.2))
ax.barh(range(len(top)), top.to_numpy(), color="#2b6a9e", height=0.62)
ax.set_yticks(range(len(top)))
ax.set_yticklabels(top.index, fontsize=7)
ax.set_xlabel(f"number of viral infections (of {len(viral)}) with a significant decrease",
              fontsize=7.5)
ax.set_xlim(0, len(viral))
ax.tick_params(axis="x", labelsize=7)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.set_title("A shared core of metabolism is suppressed", fontsize=8.5, pad=6)
fig.savefig(OUT / "fig2_shared_core.png")
plt.close(fig)

print("written:", *(p.name for p in sorted(OUT.glob("*.png"))))

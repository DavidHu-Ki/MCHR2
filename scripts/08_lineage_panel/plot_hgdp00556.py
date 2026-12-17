#!/usr/bin/env python3
"""Figure: the diagnostic panel applied to the Papuan carrier HGDP00556."""
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Patch

p = pd.read_csv("papuan_calibration.tsv", sep="\t").sort_values("pos")
D_COL, N_COL, OFF = "#2166ac", "#b2182b", "#e8e8e8"

fig, ax = plt.subplots(figsize=(13, 3.2))

# inferred Denisovan block
carried = p[(p.cls == "D") & (p.h2 == 1)]["pos"]
ax.axvspan(carried.min()/1e6, carried.max()/1e6, color="#2166ac", alpha=.07, zorder=0)

for ypos, hap, lab in [(1, "h2", "carrier haplotype (has the A allele)"),
                       (0, "h1", "other haplotype")]:
    for cls, col in [("D", D_COL), ("N", N_COL)]:
        sub = p[p.cls == cls]
        on  = sub[sub[hap] == 1]
        off = sub[sub[hap] == 0]
        ax.scatter(off["pos"]/1e6, [ypos]*len(off), marker="s", s=46,
                   c=OFF, edgecolors="none", zorder=2)
        ax.scatter(on["pos"]/1e6,  [ypos]*len(on),  marker="s", s=46,
                   c=col, edgecolors="none", zorder=3)

ax.axvline(99920992/1e6, color="k", ls="--", lw=1, zorder=4)
ax.text(99920992/1e6, 1.62, "chr6:99,920,992", ha="center", fontsize=8)

ax.set_yticks([0, 1])
ax.set_yticklabels(["other\nhaplotype", "carrier\nhaplotype"], fontsize=9)
ax.set_ylim(-0.6, 1.75)
ax.set_xlabel("chr6 position (Mb, hg38)")
ax.set_title("HGDP00556 (Papuan): archaic diagnostic panel", fontsize=11)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)

nD, nN = (p.cls == "D").sum(), (p.cls == "N").sum()
ax.legend(handles=[Patch(color=D_COL, label=f"Denisovan allele present ({nD} sites)"),
                   Patch(color=N_COL, label=f"Neanderthal allele present ({nN} sites)"),
                   Patch(color=OFF,   label="ancestral / non-archaic allele")],
          loc="lower center", bbox_to_anchor=(.5, -.62), ncol=3,
          frameon=False, fontsize=8)

plt.tight_layout()
plt.savefig("fig_papuan_calibration.png", dpi=300, bbox_inches="tight")
plt.savefig("fig_papuan_calibration.pdf", bbox_inches="tight")
print(p.groupby("cls")[["h1","h2"]].sum())

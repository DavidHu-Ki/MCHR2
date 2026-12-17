#!/usr/bin/env python3
"""Figure: archaic haplotype blocks at the MCHR2 locus."""
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

panel = pd.read_csv("mchr2_panel_for_aou.tsv", sep="\t")
FOCAL = 99920992
D_COL, N_COL, BAD = "#2166ac", "#b2182b", "#999999"

# blocks: (label, start, end, colour, alpha)
blocks = [
    ("Papuan HGDP00556 (Denisovan)",      99843181,  99990160, D_COL, .75),
    ("All of Us D-type carriers (n=22)",  99843181, 100049376, D_COL, .75),
    ("All of Us N-type carriers (n=55)",  99851694,  99964241, N_COL, .75),
    ("ToMMo 61KJPN plateau, ~1.7%",       99851694,  99964241, N_COL, .75),
    ("Cambodian LP6005441-DNA_H03",       99851694,  99894350, N_COL, .35),
]
EXCLUDED = (99736461, 99830061)

fig, ax = plt.subplots(figsize=(12, 4.4))

# excluded region
ax.add_patch(Rectangle((EXCLUDED[0]/1e6, -0.6), (EXCLUDED[1]-EXCLUDED[0])/1e6,
                       len(blocks) + 1.2, facecolor=BAD, alpha=.14, zorder=0))

# panel site ticks
for cls, col, y in [("D", D_COL, len(blocks) + 0.35), ("N", N_COL, len(blocks) + 0.05)]:
    pos = panel.loc[panel.cls == cls, "pos_hg38"] / 1e6
    ax.scatter(pos, [y]*len(pos), marker="|", s=110, c=col, lw=1.1, zorder=3)

for i, (lab, s, e, col, al) in enumerate(blocks):
    y = len(blocks) - 1 - i
    ax.add_patch(Rectangle((s/1e6, y - .28), (e - s)/1e6, .56,
                           facecolor=col, alpha=al, edgecolor="none", zorder=2))
    ax.text(99.715, y, lab, ha="right", va="center", fontsize=9)
    ax.text(e/1e6 + .004, y, f"{(e-s)/1000:.0f} kb", va="center", fontsize=7.5, color="0.35")

ax.axvline(FOCAL/1e6, color="k", ls="--", lw=1.1, zorder=4)
ax.text(FOCAL/1e6, len(blocks) + 0.72, "chr6:99,920,992 G>A",
        ha="center", fontsize=8.5)

ax.text(99.715, len(blocks) + 0.35, "Denisovan-diagnostic sites", ha="right",
        va="center", fontsize=8, color=D_COL)
ax.text(99.715, len(blocks) + 0.05, "Neanderthal-diagnostic sites", ha="right",
        va="center", fontsize=8, color=N_COL)

ax.set_xlim(99.50, 100.13)
ax.set_ylim(-0.6, len(blocks) + 1.0)
ax.set_yticks([])
ax.set_xlabel("chr6 position (Mb, hg38)")
ax.set_title("Two archaic haplotypes at the MCHR2 locus", fontsize=12, loc="left")
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)

ax.legend(handles=[Patch(color=D_COL, alpha=.75, label="Denisovan"),
                   Patch(color=N_COL, alpha=.75, label="Neanderthal"),
                   Patch(color=BAD,  alpha=.14, label="excluded (miscalled in HGDP)")],
          loc="lower right", frameon=False, fontsize=8.5, ncol=3)

plt.tight_layout()
plt.savefig("fig_mchr2_blocks.png", dpi=300, bbox_inches="tight")
plt.savefig("fig_mchr2_blocks.pdf", bbox_inches="tight")

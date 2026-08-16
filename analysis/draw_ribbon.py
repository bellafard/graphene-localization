#!/usr/bin/env python3
"""Draw a schematic of the graphene (honeycomb) nanoribbon and the transfer
direction used by the transfer-matrix calculation.

Produces figures/honeycomb_ribbon.png.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import RegularPolygon, FancyArrow

OUT = "honeycomb_ribbon.png"

r = 1.0                      # hexagon circumradius
ncols, nrows = 12, 3         # length (columns) x width (rows of hexagons)
dx = 1.5 * r
dy = np.sqrt(3) * r
slice_col = 6                # highlight one transfer slice

fig, ax = plt.subplots(figsize=(9, 3.2))

for c in range(ncols):
    for rr in range(nrows):
        x = c * dx
        y = rr * dy + (c % 2) * (dy / 2)
        highlight = (c == slice_col or c == slice_col + 1)
        hexagon = RegularPolygon(
            (x, y), numVertices=6, radius=r, orientation=np.pi / 6,
            facecolor=("#f6c453" if highlight else "#eef2f7"),
            edgecolor="#33415c", linewidth=1.3,
        )
        ax.add_patch(hexagon)

# transfer / propagation direction
y_arrow = nrows * dy + 0.2 * dy
ax.add_patch(FancyArrow(0.2 * dx, y_arrow, (ncols - 1.4) * dx, 0,
                        width=0.03, head_width=0.35, head_length=0.5,
                        length_includes_head=True, color="#c0392b"))
ax.text((ncols - 1) * dx / 2, y_arrow + 0.55, "transfer direction",
        ha="center", va="bottom", fontsize=12, color="#c0392b")

# width bracket
x_left = -0.9
ax.annotate("", xy=(x_left, -0.6), xytext=(x_left, (nrows - 1) * dy + dy / 2 + 0.6),
            arrowprops=dict(arrowstyle="<->", color="#33415c"))
ax.text(x_left - 0.5, ((nrows - 1) * dy) / 2, r"width $m$", rotation=90,
        ha="center", va="center", fontsize=12, color="#33415c")

ax.text(slice_col * dx + dx / 2, -1.7, "one transfer slice", ha="center",
        va="top", fontsize=11, color="#b8860b")

ax.set_aspect("equal")
ax.axis("off")
ax.set_xlim(x_left - 1.2, (ncols - 1) * dx + 1.2)
ax.set_ylim(-2.2, y_arrow + 1.2)
fig.tight_layout()
fig.savefig(OUT, dpi=150, bbox_inches="tight")
print("wrote", OUT)

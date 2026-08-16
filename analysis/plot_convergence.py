#!/usr/bin/env python3
"""Plot convergence of the transfer-matrix Lyapunov exponents.

Reads lyapunov_convergence.dat (columns: N, gamma_0..gamma_{m-1}, xi) and shows
the running Lyapunov estimates as a function of the number of transfer slices N.
Each channel settles onto a constant plateau -- the true Lyapunov exponent --
demonstrating that the corrected accumulator converges (the original code's
re-zeroed accumulator instead decayed as 1/N).

Usage:  python3 plot_convergence.py [lyapunov_convergence.dat] [out.png]
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "lyapunov_convergence.dat"
OUT = sys.argv[2] if len(sys.argv) > 2 else "lyapunov_convergence.png"

arr = np.loadtxt(DATA)
N = arr[:, 0]
gammas = arr[:, 1:-1]          # the m Lyapunov channels
m = gammas.shape[1]

fig, ax = plt.subplots(figsize=(7, 4.8))
cmap = plt.get_cmap("viridis")
for j in range(m):
    ax.semilogx(N, gammas[:, j], "-", lw=1.3, color=cmap(j / max(m - 1, 1)))
ax.set_xlabel(r"number of transfer slices  $N$")
ax.set_ylabel(r"running Lyapunov estimate  $\gamma_j(N)$")
ax.set_title(r"Convergence of the Lyapunov spectrum ($m=%d$ channels, $W=1$)" % m)
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)

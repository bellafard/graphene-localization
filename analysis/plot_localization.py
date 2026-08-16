#!/usr/bin/env python3
"""Plot the localization length vs disorder strength for the graphene ribbon.

Reads localization_vs_disorder.dat (columns: W, xi) produced by the disorder
sweep and plots xi(W) on a log scale.  The localization length shrinks rapidly
as Anderson disorder increases -- the defining signature of localization in a
quasi-1D conductor.

Usage:  python3 plot_localization.py [localization_vs_disorder.dat] [out.png]
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "localization_vs_disorder.dat"
OUT = sys.argv[2] if len(sys.argv) > 2 else "localization_length_vs_disorder.png"

W, xi = np.loadtxt(DATA, unpack=True)

fig, ax = plt.subplots(figsize=(7, 4.8))
ax.semilogy(W, xi, "o-", ms=5, lw=1.6, color="#2b6cb0")
ax.set_xlabel(r"disorder strength  $W$")
ax.set_ylabel(r"localization length  $\xi = 1/\gamma_{\min}$  (slices)")
ax.set_title("Anderson localization in a disordered graphene nanoribbon")
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)

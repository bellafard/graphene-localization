# Anderson Localization in Graphene Nanoribbons

A transfer-matrix study of electronic **localization in disordered graphene**
(honeycomb-lattice) nanoribbons. The code computes the **Lyapunov exponents** of
the tight-binding transfer matrix and, from them, the **localization length** —
the length scale over which an electronic wavefunction decays inside a disordered
ribbon.

Author: **Arash Bellafard** (UCLA, 2011).

---

## Background

Graphene is a single sheet of carbon atoms on a honeycomb lattice; near the Dirac
points its low-energy electrons behave like massless relativistic particles,
which makes its transport properties unusually sensitive to disorder. Any real
sample has disorder — vacancies, adsorbates, substrate potentials — and a central
question is how that disorder localizes electrons and cuts off conduction.

In one and quasi-one dimension, scaling theory says that **any** amount of
disorder eventually localizes all electronic states: the wavefunction envelope
decays exponentially, `|ψ(x)| ~ exp(-x/ξ)`, with a finite localization length
`ξ`. A long, narrow graphene ribbon is exactly such a quasi-1D conductor, so it
localizes, and `ξ(W)` — how the localization length depends on disorder strength
`W` — characterizes its transport.

## Method: transfer matrix + Lyapunov exponents

The tight-binding Schrödinger equation on the ribbon is recast as a **transfer
matrix** that advances the electronic amplitudes from one transverse slice of the
honeycomb lattice to the next:

![Honeycomb nanoribbon and the transfer direction](figures/honeycomb_ribbon.png)

Multiplying many random slices would overflow numerically, so the standard
approach propagates a set of `m` orthonormal vectors and re-orthonormalizes them
(Gram–Schmidt) at every slice. The average logarithmic growth rates of the vector
norms are the **Lyapunov exponents** `γⱼ`. They converge to well-defined
constants as the ribbon lengthens:

![Convergence of the Lyapunov spectrum](figures/lyapunov_convergence.png)

The **smallest positive** Lyapunov exponent is the slowest decay rate in the
system and therefore sets the localization length, `ξ = 1/γ_min` (in units of the
slice spacing).

## Result: localization length vs disorder

Sweeping the on-site disorder strength `W` (potentials drawn uniformly from
`[-W/2, W/2]`), the localization length falls off rapidly — from ~10³ slices at
weak disorder to ~10 slices at strong disorder — the defining signature of
Anderson localization in a quasi-1D conductor:

![Localization length vs disorder strength](figures/localization_length_vs_disorder.png)

Reproduce both figures with `make figures` (a few seconds).

## A note on correctness

This is a cleaned version of the original 2011 code. Along the way I fixed a real
bug: the Lyapunov accumulator was re-initialized *inside* the propagation loop,
so the reported exponents decayed as `1/N` with the ribbon length `N` instead of
converging. Here the accumulator is initialized once and averaged over all
slices, so the exponents converge to the true constants (as the convergence plot
shows), and the per-slice matrix allocations were hoisted out of the inner loop.
The figures above are generated fresh by the corrected code.

## Repository layout

```
.
├── src/
│   ├── honeycomb.hpp                  transfer-matrix engine (header-only)
│   └── honeycomb_transfer_matrix.cc   main program (Lyapunov spectrum + xi)
├── analysis/
│   ├── plot_localization.py           xi(W) figure
│   ├── plot_convergence.py            Lyapunov convergence figure
│   └── draw_ribbon.py                 honeycomb-ribbon schematic
├── demo/
│   ├── lyapunov_convergence.cc        logs running Lyapunov estimates
│   ├── run_disorder_sweep.sh          sweeps W -> localization_vs_disorder.dat
│   ├── localization_vs_disorder.dat   sample output
│   └── lyapunov_convergence.dat       sample output
├── figures/
├── Makefile
└── LICENSE
```

## Build & run

Requires a C++ compiler and Python 3 (`numpy`, `matplotlib`).

```bash
make                 # build ./bin/honeycomb_tm and ./bin/lyapunov_convergence
make figures         # run the sweeps and regenerate figures/

# or directly:
g++ -O2 src/honeycomb_transfer_matrix.cc -o honeycomb_tm
./honeycomb_tm 16 2000 10 1.0     # m=16, n=2000 blocks, s=10 slices/block, W=1
```

The program prints the Lyapunov spectrum and localization length, and appends the
spectrum to `lyapunov_m<mmm>.dat`.

## References

- A. H. Castro Neto, F. Guinea, N. M. R. Peres, K. S. Novoselov, A. K. Geim,
  *The electronic properties of graphene*, Rev. Mod. Phys. **81**, 109 (2009).
- A. MacKinnon and B. Kramer, *One-parameter scaling of localization length and
  conductance in disordered systems*, PRL **47**, 1546 (1981).
- B. Kramer and A. MacKinnon, *Localization: theory and experiment*,
  Rep. Prog. Phys. **56**, 1469 (1993).

## License

Released under the MIT License — see [LICENSE](LICENSE).

# Anderson Localization in Graphene Nanoribbons

A transfer-matrix study of electronic **localization in disordered graphene**
(honeycomb-lattice) nanoribbons. The code multiplies the tight-binding transfer
matrices of many disordered slices, extracts the full **Lyapunov spectrum** via
Oseledec's theorem, and reads off the **localization length** — the scale over
which an electronic wavefunction decays inside a disordered ribbon — as a
function of disorder strength.

Author: **Arash Bellafard** (UCLA, 2011).

---

## Graphene and its Dirac electrons

Graphene is a single sheet of carbon atoms arranged on a honeycomb lattice — two
interpenetrating triangular sublattices, $A$ and $B$. One $p_z$ orbital per site
with nearest-neighbour hopping gives the tight-binding Hamiltonian

$$
H = -t \sum_{\langle i,j\rangle} \left( c_i^\dagger c_j + \mathrm{h.c.} \right) + \sum_i V_i  c_i^\dagger c_i ,
$$

where $t$ is the hopping amplitude ($\approx 2.7$ eV) and $V_i$ a random on-site
potential. In the clean limit the two sublattices produce two bands that touch at
two inequivalent corners of the Brillouin zone, the Dirac points $K$ and $K'$.
Expanding around them, the spectrum is **linear**,

$$
E(\mathbf{k}) \approx \pm  \hbar v_F  |\mathbf{k}| ,
$$

with Fermi velocity $v_F = \frac{3 t a}{2 \hbar} \approx 10^6$ m/s ($a$ the lattice
constant). Graphene's low-energy carriers therefore behave as massless Dirac
fermions — a chiral, relativistic character that makes their response to disorder
subtle and interesting, and motivates studying how disorder ultimately localizes
them.

The disorder here is diagonal (Anderson) disorder: the site potentials $V_i$ are
independent and uniformly distributed, $P(V) = 1/W$ for $|V| \le W/2$, so $W$ sets
the disorder strength.

## Scaling theory of localization

The scaling theory of localization (Abrahams, Anderson, Licciardello &
Ramakrishnan, 1979) describes how the dimensionless conductance $g$ evolves with
system size $L$ through a single **beta function**,

$$
\beta(g) = \frac{d \ln g}{d \ln L} .
$$

Its sign decides the fate of the electrons. In one and two dimensions $\beta(g) < 0$
for all $g$, so $g$ flows to zero as $L$ grows: **any** disorder eventually
localizes every state, with an exponentially decaying wavefunction envelope

$$
|\psi(x)| \sim e^{-x/\xi} ,
$$

and a finite localization length $\xi$. A long, narrow graphene ribbon is a
quasi-one-dimensional conductor, so it always localizes; the physics is in the
*scale* $\xi(W)$ — how far an electron spreads before disorder confines it.
(Pristine two-dimensional graphene right at the Dirac point is a celebrated
marginal exception, protected by chiral/valley symmetry; a ribbon with generic
scalar disorder localizes conventionally, the regime computed here.)

## Method: transfer matrix and Lyapunov exponents

The stationary Schrödinger equation $H\psi = E\psi$ can be reorganized into a
recursion that propagates the amplitudes column-by-column along the ribbon.
Writing $\psi_n$ for the vector of amplitudes on transverse slice $n$ (width $M$),
the equation on that slice reads

$$
\psi_{n+1} = (E - H_n)  \psi_n - \psi_{n-1} ,
$$

a linear map $(\psi_{n+1}, \psi_n) = T_n (\psi_n, \psi_{n-1})$ with a
$2M \times 2M$ **transfer matrix** $T_n$. Propagating across $N$ slices is the
ordered product $\mathcal{T}_N = T_N \cdots T_2 T_1$.

![Honeycomb nanoribbon and the transfer direction](figures/honeycomb_ribbon.png)

By Oseledec's multiplicative ergodic theorem the limit

$$
\Gamma = \lim_{N \to \infty} \left( \mathcal{T}_N^\dagger \mathcal{T}_N \right)^{1/(2N)}
$$

exists, and its eigenvalues $e^{\gamma_j}$ define the **Lyapunov exponents**
$\gamma_1 \ge \gamma_2 \ge \cdots \ge \gamma_M > 0$. A naive product would overflow
and collapse onto the single fastest-growing direction, so in practice one
propagates $M$ orthonormal vectors and re-orthonormalizes them (Gram–Schmidt) at
every slice (Benettin et al.); the running averages of the log-norms give the
exponents,

$$
\gamma_j = \lim_{N \to \infty} \frac{1}{N} \sum_{n=1}^{N} \ln \left\| v_j^{(n)} \right\| .
$$

Each $\gamma_j$ is a spatial decay rate; the **smallest** one is the slowest decay
and therefore fixes the localization length,

$$
\xi = \frac{1}{\gamma_{\min}} ,
$$

measured in units of the inter-slice spacing. Because these exponents are
*self-averaging* limits, they converge to sharp constants as the ribbon lengthens —
the numerical signature that the calculation has reached the long-ribbon
(thermodynamic) limit:

![Convergence of the Lyapunov spectrum](figures/lyapunov_convergence.png)

## Result: localization length vs disorder

Sweeping the on-site disorder strength $W$, the localization length falls off
rapidly — from $\sim 10^3$ slices at weak disorder to $\sim 10$ at strong disorder
— the defining signature of Anderson localization in a quasi-one-dimensional
conductor:

![Localization length vs disorder strength](figures/localization_length_vs_disorder.png)

## Finite-size scaling

The transfer-matrix Lyapunov exponents are also the engine behind the
**finite-size scaling** approach to Anderson transitions (MacKinnon & Kramer).
Defining the *reduced* localization length of a width-$M$ ribbon,
$\Lambda_M = \xi_M / M$, one-parameter scaling asserts a collapse

$$
\Lambda_M = f\left( \frac{\xi_\infty(W)}{M} \right) ,
$$

so plotting $\Lambda_M$ against $W$ for several widths exposes the flow: $\Lambda_M$
*grows* with $M$ in a metal, *shrinks* in an insulator, and is *scale-invariant* at
a mobility edge. In genuinely quasi-1D systems there is no metallic phase, so
$\Lambda_M$ decreases with $M$ for every $W > 0$ — each ribbon is an insulator once
long enough, with the confinement scale $\xi(W)$ computed above. The same
machinery, applied to wider strips, is how mobility edges and the critical
exponents of the 3D Anderson transition are pinned down.

## A note on correctness

This is a cleaned version of the original 2011 code. Along the way I fixed a real
bug: the Lyapunov accumulator was re-initialized *inside* the propagation loop, so
the reported exponents decayed as $1/N$ with the ribbon length $N$ instead of
converging. Here the accumulator is initialized once and averaged over all slices,
so the exponents converge to the true constants (as the convergence plot shows),
and the per-slice matrix allocations were hoisted out of the inner loop. The
figures above are generated fresh by the corrected code.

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

- P. W. Anderson, *Absence of diffusion in certain random lattices*,
  Phys. Rev. **109**, 1492 (1958).
- E. Abrahams, P. W. Anderson, D. C. Licciardello, T. V. Ramakrishnan, *Scaling
  theory of localization*, Phys. Rev. Lett. **42**, 673 (1979).
- A. MacKinnon and B. Kramer, *One-parameter scaling of localization length and
  conductance in disordered systems*, Phys. Rev. Lett. **47**, 1546 (1981).
- B. Kramer and A. MacKinnon, *Localization: theory and experiment*,
  Rep. Prog. Phys. **56**, 1469 (1993).
- A. H. Castro Neto, F. Guinea, N. M. R. Peres, K. S. Novoselov, A. K. Geim,
  *The electronic properties of graphene*, Rev. Mod. Phys. **81**, 109 (2009).
- F. Evers and A. D. Mirlin, *Anderson transitions*,
  Rev. Mod. Phys. **80**, 1355 (2008).

## License

Released under the MIT License — see [LICENSE](LICENSE).

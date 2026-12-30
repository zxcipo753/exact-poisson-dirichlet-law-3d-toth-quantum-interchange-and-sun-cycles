# Poisson–Dirichlet laws for three-dimensional quantum interchange: the exact PD(2) law for the Tóth model and the normalized PD(N) shape for SU(N)

Qian Peng and Peiwei Wu  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25738840)

## Why a spin projection leaves the ranks undetermined

Give the masses $2^{-i}$, $i\ge1$, independent fair signs. The signed sum is uniform on $[-1,1]$, as it is for $\mathrm{PD}(2)$. The two laws also give the same probability that two independent samples share a part. Three samples separate them.

| Probability that all samples share a part | $2^{-i}$ | $\mathrm{PD}(2)$ |
|---|---:|---:|
| Two samples | $1/3$ | $1/3$ |
| Three samples | $1/7$ | $1/6$ |

A swap on a cycle cuts it at the cyclic separation of the sites. Marking many sites in a single translated box and changing the early clocks reconnects the pieces by an independent Ewens permutation. If each long arc supplies a positive fraction of the box, the pieces become small and the ranked shape follows. This is the extra spatial information used in the paper.

## Results

Start interchange from the identity on a periodic cube of side $L$ in three dimensions. Independent rate-one clocks ring on unordered nearest-neighbor bonds up to time $\beta$. Give the history weight $N$ per final cycle. Let $X_L$ be the decreasing cycle lengths divided by $L^3$. Limits run through all integer side lengths, coordinatewise or equivalently in any fixed $\ell^p$ with $1<p<\infty$.

**Theorem 1.** For $N=2$ and sufficiently large fixed $\beta$,
$$
X_L\Rightarrow 2mP,\qquad P\sim\mathrm{PD}(2),\qquad
1-\beta^{-9/10}\le 2m\le1-e^{-12\beta}.
$$
Here $m$ is the right derivative of spin pressure at zero. A single-site pin test gives the lower bound and isolated sites give the strict upper bound.

**Theorem 4.** Fix an integer $N\ge3$, $0<\epsilon<1$ and then $\beta\ge\beta_0(N,\epsilon)$. For a field counting one color let $a_-$ be the left pressure derivative at zero and $\rho=1-Na_-$. We prove long-range order with $\rho\ge1-\epsilon$. Every subsequential rank limit is $X=MP$ with $P\sim\mathrm{PD}(N)$ independent of $M$ and $1-\epsilon\le M\le\rho$ almost surely. Along the full sequence,
$$
X_L/\|X_L\|_2\ \Rightarrow\ P/\|P\|_2 .
$$

The sum-one partition $X/M$ is defined after taking the rank limit, with $M=\sum_iX_i$. The finite-volume sum is always one. For $N\ge3$ both uniqueness of the mass law across subsequences and saturation $M=\rho$ at fixed $\beta$ remain open. The temperature threshold depends on $\epsilon$.

## Reading guide

| Sections | Argument |
|---|---|
| 1–3 | Theorems 3 and 2. The old marks carry a factor $\theta^{-K}$ for $K$ touched cycles. A Fourier kernel converts whole-cycle control into arc control at integer weights. Attaining the pressure bound $\rho^2/(N+1)$ as a limit is equivalent to the full law $\rho\,\mathrm{PD}(N)$. |
| 4–6 | Sparse pins, cell comparison and a harmonic minorant fix the qubit radius on all integer sides. |
| 7–10 | A measured shell starts the direction estimates. Exchange currents, two-color compressions and a multiscale induction propagate them. |
| 11 | A diagonal insertion cancels the unknown ratio of aligned averages. The visit criterion gives the independent shape. |
| 12 | Proposition 12.2 characterizes saturation by maximal radius in every extreme decomposition of each periodic local limit within the translation-invariant zero-field equilibrium face. The finite-range slope test in Lemma 12.3 is sufficient. |
| A–B | Uniform split–merge drift, finite-graph field zeros and the switch-circuit obstruction. |

## Release history

**v1.2.1 · 2026-12-30.** This source revision of v1.1.1 keeps the manuscript date December 29, 2026. It opens with the fair-sign example, separates the local likelihood from independent reconnection, and uses one Fourier calculation for both spin-flip traces. The pressure ceiling now precedes identification of the shape. The qubit and matrix estimates have named intermediate results. The saturation gap is isolated from the sufficient pressure test. A cyclic-interval argument classifies the five-wire outcomes, all of which are still enumerated by the program. New tests cover the sign example and the diagonal zero mode. Explicit tensor contractions avoid platform-dependent matrix-product warnings.

The [first release, v1.0.0](https://doi.org/10.5281/zenodo.25738841), appeared on 2026-12-29 as *The exact Poisson–Dirichlet law PD(2) for macroscopic cycles in the three-dimensional Tóth quantum interchange process and SU(N) characterizations*. See also the [v1.1.0 deposit](https://doi.org/10.5281/zenodo.25740526).

Version 1.2.1 retains all 20 references from v1.1.1 and adds none. Of the eight entries absent from v1.0.0, one is by the authors. All seven third-party works were published or first posted before the first release.

## Reproducing the calculations

Use Python 3.8 or later with NumPy installed in the active environment. The source release contains no compiled PDF. From this directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The program first checks the LaTeX source for balanced groups, environments and math delimiters, then resolves references and citations. The exact calculations cover Ewens counts, colorings, rerouting, stopped kernels, traces, exponent margins, swap words, slab cancellation, exterior products, field polynomials and pin circuits. Numerical checks cover Fourier and replica identities, phase and angular integrals, sampled matrix compressions and a qutrit surface measurement. Growing-volume estimates and convergence in law are analytic.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

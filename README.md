# Poisson–Dirichlet laws for three-dimensional quantum interchange: the exact PD(2) law for the Tóth model and the normalized PD(N) shape for SU(N)

Qian Peng and Peiwei Wu  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 29, 2026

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
c\beta^{-3/2}\le 1-2m\le C\beta^{-3/2}.
$$
Here $m$ is the right derivative of spin pressure at zero. A single-site return estimate and a spin-wave bound give the two sides. The known two-color Bloch asymptotics are sharper.

**Theorems 2 and 3.** On growing finite graphs with time-homogeneous nonnegative rates and integer weight $N\ge3$, a conditional $\mathrm{PD}(a)$ shape given positive limiting mass requires $a\ge N$, even if shape and mass are dependent. On the tori, for every $N\ge2$ the pressure ceiling satisfies $\rho_N\le 1-e^{-6\beta}$. A lower bound on visits of long arcs to a translated box identifies the independent $\mathrm{PD}(\theta)$ shape at any positive cycle weight $\theta$.

**Theorem 4.** Fix an integer $N\ge3$, $0<\epsilon<1$ and then $\beta\ge\beta_0(N,\epsilon)$. For a field counting one color let $a_-$ be the left pressure derivative at zero and $\rho=1-Na_-$. We prove long-range order with $\rho\ge1-\epsilon$. Every subsequential rank limit is $X=MP$ with $P\sim\mathrm{PD}(N)$ independent of $M$ and $1-\epsilon\le M\le\rho$ almost surely. Along the full sequence,
$$
X_L/\|X_L\|_2\ \Rightarrow\ P/\|P\|_2 .
$$

Use the same global ordering of cycles to record their fractions $Y_L$ of any deterministic rectangular box whose three side lengths tend to infinity. In every joint limit,
$$
(X,Y)=(MP,SP),\qquad 1-\epsilon\le S\le\rho,\qquad \mathbb{E}[S\mid M]=M.
$$
The partition $P$ is independent of the two masses, so $\mathbb{E}[Y\mid X]=X$. This holds jointly for any fixed finite list of boxes. At weight two the corresponding masses all equal $2m$.

For each fixed $N\ge2$, the gap between one and the pressure ceiling satisfies
$$
\liminf_{\beta\to\infty}\beta^{3/2}(1-\rho_N)\ \ge\ \frac{N\zeta(3/2)}{(4\pi)^{3/2}}.
$$

**Box fluctuations.** At the temperatures of Theorem 4, let $u_r$ be the average of the matrix measurement records on a dyadic cube of side $r$. For every fixed $0<d<m_\infty$ and $\eta>0$, the probability of $|u_r|<d$ lies between $\exp(-C_{N,d}\beta r)$ and $\exp(-c_\eta r^{1-\eta})$ for sufficiently large $r$ on the tori of Proposition 12.4. This determines the power of $r$ in the negative logarithm. The linear rate remains undetermined.

The sum-one partition $X/M$ is defined after taking the rank limit, with $M=\sum_iX_i$. The finite-volume sum is always one. For $N\ge3$ both uniqueness of the mass law across subsequences and saturation $M=\rho$ at fixed $\beta$ remain open. The temperature threshold depends on $\epsilon$.

## Reading guide

| Sections | Argument |
|---|---|
| 1–3 | Theorems 3 and 2. The old marks carry a factor $\theta^{-K}$ for $K$ touched cycles. A Fourier kernel converts whole-cycle control into arc control at integer weights. Attaining the pressure bound $\rho^2/(N+1)$ as a limit is equivalent to the full law $\rho\,\mathrm{PD}(N)$. |
| 4–6 | Sparse pins, cell comparison and a harmonic minorant fix the qubit radius on all integer sides. |
| 7–10 | A measured shell starts the direction estimates. Exchange currents, two-color compressions and a multiscale induction propagate them. |
| 11 | A diagonal insertion cancels the unknown ratio of aligned averages. Applying the same reconnection to volume and box weights gives their common independent shape. |
| 12 | Proposition 12.2 characterizes saturation by maximal radius in every extreme decomposition of each periodic local limit within the translation-invariant zero-field equilibrium face. Lemma 12.3 gives a sufficient slope test. Proposition 12.4 separates left derivatives from finite differences by slowly rotating the local spin basis. |
| A–B | Uniform split–merge drift, finite-graph field zeros and the switch-circuit obstruction. |

## Publication history

The [first deposit](https://doi.org/10.5281/zenodo.25738841) was titled *The exact Poisson–Dirichlet law PD(2) for macroscopic cycles in the three-dimensional Tóth quantum interchange process and SU(N) characterizations*. The [expanded treatment](https://doi.org/10.5281/zenodo.25740526) includes the proof of order and the normalized shape for higher colors.

## Reproducing the calculations

Use Python 3.8 or later with NumPy installed in the active environment. From the full source directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The checksum manifest covers the source, program, citation and repository metadata. If the archive omits the hidden metadata file, the full manifest can be checked in the corresponding GitHub source archive.

The program first checks the LaTeX source for balanced groups, environments and math delimiters, then resolves references and citations. The exact calculations cover Ewens counts, colorings, reconnected site sets, two-site double commutators and rotation frequencies at two through six colors, stopped kernels, traces, exponent margins, swap words, slab cancellation, exterior products, field polynomials and pin circuits. Numerical checks cover averaged rotations of matrix units, Fourier and replica identities, phase and angular integrals, sampled matrix compressions and a qutrit surface measurement. Growing-volume estimates and convergence in law are analytic.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

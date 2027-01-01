# Poisson–Dirichlet Shapes and Macroscopic Cycle Mass in Three-Dimensional Quantum Interchange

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

A transposition within a cycle cuts it at the cyclic separation of the sites. When each long arc supplies a positive fraction of one translated box, many marks in that box cut the macroscopic cycles into small pieces. After reweighting the marked configurations, a local change of clocks reconnects the pieces by one independent Ewens permutation. It acts simultaneously on their volume and box weights.

## Results

Start interchange from the identity on a periodic cube of side $L$ in three dimensions. Independent rate-one clocks ring on unordered nearest-neighbor bonds up to time $\beta$. Give the history weight $N$ per final cycle. Let $X_L$ be the decreasing cycle lengths divided by $L^3$. Limits run through all integer side lengths, coordinatewise or equivalently in any fixed $\ell^p$ with $1<p<\infty$.

**Theorem 1.** For $N=2$ and sufficiently large fixed $\beta$,
$$
X_L\Rightarrow 2mP,\qquad P\sim\mathrm{PD}(2),\qquad
c\beta^{-3/2}\le 1-2m\le C\beta^{-3/2}.
$$
Here $m$ is the right derivative of spin pressure at zero. A single-site return estimate and a spin-wave bound give the two sides. The known two-color Bloch asymptotics are sharper.

**Theorem 2.** Fix an integer $N\ge3$, $0<\epsilon<1$ and then $\beta\ge\beta_0(N,\epsilon)$. For a field counting one color let $a_-$ be the left pressure derivative at zero and $\rho=1-Na_-$. We prove long-range order with $\rho\ge1-\epsilon$. Every subsequential rank limit is $X=MP$ with $P\sim\mathrm{PD}(N)$ independent of $M$ and $1-\epsilon\le M\le\rho$ almost surely. Along the full sequence,
$$
X_L/\|X_L\|_2\ \Rightarrow\ P/\|P\|_2 .
$$

In the same global cycle order, record the fractions $Y_L$ of any deterministic rectangular box whose three side lengths tend to infinity. In every joint limit,
$$
(X,Y)=(MP,SP),\qquad 1-\epsilon\le S\le\rho,\qquad \mathbb{E}[S\mid M]=M.
$$
The partition $P$ is independent of the two masses, so $\mathbb{E}[Y\mid X]=X$. This holds jointly for any fixed finite list of boxes. Proposition 11.3 extends the joint law to deterministic probability weights whose total variation under each unit lattice shift tends to zero. At weight two the corresponding masses all equal $2m$.

**Theorems 3 and 4.** A lower bound on visits of long arcs to a translated box identifies the independent $\mathrm{PD}(\theta)$ shape at any positive cycle weight $\theta$. On growing finite graphs with time-homogeneous nonnegative rates and integer weight $N\ge3$, a $\mathrm{PD}(a)$ shape conditional on positive limiting mass requires $a\ge N$, even if shape and mass are dependent. On the tori, for every $N\ge2$ the pressure ceiling satisfies $\rho_N\le 1-e^{-6\beta}$.

For each fixed $N\ge2$, the gap between one and the pressure ceiling satisfies
$$
\liminf_{\beta\to\infty}\beta^{3/2}(1-\rho_N)\ \ge\ \frac{N\zeta(3/2)}{(4\pi)^{3/2}}.
$$

**Box fluctuations.** At the temperatures of Theorem 2, let $u_r$ be the average of the matrix measurement records on a dyadic cube of side $r$. For every fixed $0<d<m_\infty$ and $\eta>0$, the probability of $|u_r|<d$ lies between $\exp(-C_{N,d}\beta r)$ and $\exp(-c_\eta r^{1-\eta})$ for sufficiently large $r$ on the tori of Proposition 12.5. This determines the power of $r$ in the negative logarithm. The linear rate remains undetermined.

The sum-one partition $X/M$ is defined after taking the rank limit, with $M=\sum_iX_i$. The finite-volume sum is always one. For $N\ge3$ both uniqueness of the mass law across subsequences and saturation $M=\rho$ at fixed $\beta$ remain open. The temperature threshold depends on $\epsilon$.

## Reading guide

| Sections | Argument |
|---|---|
| 1–3 | Theorems 3 and 4. The old marks carry a factor $\theta^{-K}$ for $K$ touched cycles. A Fourier kernel converts whole-cycle control into arc control at integer weights. Attaining the pressure bound $\rho^2/(N+1)$ as a limit is equivalent to the full law $\rho\,\mathrm{PD}(N)$. |
| 4–6 | Sparse pins, cell comparison and a harmonic minorant fix the qubit radius on all integer sides. |
| 7–10 | A measured shell starts the direction estimates. Exchange currents, two-color compressions and a multiscale induction propagate them. |
| 11 | One diagonal insertion measures proportionality at zero field and arc visits in a weak field. Lemma 1.5 applies one reconnection to all observation weights before sorting by global volume. |
| 12 | Proposition 12.2 characterizes saturation by maximal radius in every extreme decomposition of each periodic local limit within the translation-invariant zero-field equilibrium face. Lemma 12.3 gives a sufficient slope test. Lemma 12.4 strengthens the joint failure estimate at fixed temperature. Proposition 12.5 separates left derivatives from finite differences by slowly rotating the local spin basis. |
| A–B | Uniform split–merge drift, finite-graph field zeros and the switch-circuit obstruction. |

## Publication history

The [first deposit](https://doi.org/10.5281/zenodo.25738841) was titled *The exact Poisson–Dirichlet law PD(2) for macroscopic cycles in the three-dimensional Tóth quantum interchange process and SU(N) characterizations*. The [expanded treatment](https://doi.org/10.5281/zenodo.25740526) includes the proof of order and the normalized shape for higher colors.

## Reproducing the calculations

The checks require Python 3.8 or later and NumPy. The command below uses isolated mode, so NumPy must be importable outside the user site directory, for example in a virtual environment. Run it from the full source directory.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The release checksum manifest covers the manuscript source and PDF, the verification program, the README and the citation file.

The program checks the source for balanced groups, environments and math delimiters, then resolves references and citations. Its finite tests cover the following cases.

- Exact enumeration covers binary sign grids, the third-moment gap, Ewens counts and two-color compositions through seven labels, reconnected site sets on four marked sites with a spectator, finite color traces, minors and stopped kernels of a four-wire word, all sixteen five-wire outcomes and a two-step switch circuit.
- Other exact checks cover two-site double commutators and rotation frequencies for $2\le N\le6$, 23 exponent margins for the initial powers, six surface improvements, swap paths through six edges, extrapolation through degree 32, two-vertex slab cancellation, exterior products and the zero-mode coefficient, 216 four-site diagonal-insertion traces at $a=6/7$, the three-site heat polynomial and selected edge discriminants.
- Floating-point tests cover averaged rotations of matrix units, Fourier diagonalization, replica matrices, Laplacian cancellation at $B=2,W=4,L=9$, qutrit surface measurements, a path inequality, angular quadrature, phase selection, sampled compression ranks and the three-eigenvalue identity.

The spatial and pressure estimates, multiscale induction, harmonic selection and convergence in law are analytic.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

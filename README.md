# Poisson–Dirichlet laws for three-dimensional quantum interchange: the exact PD(2) law for the Tóth model and the normalized PD(N) shape for SU(N)

Qian Peng and Peiwei Wu  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

Zenodo Concept DOI: https://doi.org/10.5281/zenodo.25738840 (current release v1.1.1; prior [v1.1.0 deposit](https://doi.org/10.5281/zenodo.25740526)).  
The [v1.0.0 deposit](https://doi.org/10.5281/zenodo.25738841) appeared under the title *The exact Poisson–Dirichlet law PD(2) for macroscopic cycles in the three-dimensional Tóth quantum interchange process and SU(N) characterizations*.

## Ranked cycles at low temperature

Start from the identity on the three-dimensional periodic cube of side $L$. Put independent rate-one Poisson clocks on unordered nearest-neighbor bonds up to exchange time $\beta$. Weight the history by $N$ per cycle of the final permutation. The sequence $X_L$ lists cycle lengths in decreasing order divided by $L^3$. We take limits through all integer sides, coordinatewise or equivalently in any fixed $\ell^p$ with $1<p<\infty$.

**Two colors, Theorem 1.** For sufficiently large fixed $\beta$, the Tóth law satisfies

$$
X_L\Rightarrow 2mP,\qquad P\sim\mathrm{PD}(2),\qquad
1-\beta^{-9/10}\le 2m\le1-e^{-12\beta}.
$$

Here $m$ is the right zero-field derivative of the spin pressure. The lower bound comes from the singleton case of (13). Isolated sites give the strict upper bound.

**Higher colors, Theorem 4.** Fix an integer $N\ge3$ and $0<\epsilon<1$, then fix $\beta\ge\beta_0(N,\epsilon)$. Let $a_-$ be the left zero-field pressure derivative for a field counting one color and put $\rho=1-Na_-$. We prove long-range order with $\rho\ge1-\epsilon$. Every rank limit $X$ has law $MP$, where $P\sim\mathrm{PD}(N)$ is independent of $M$ and $1-\epsilon\le M\le\rho$ almost surely. In particular,

$$
\frac{X_L}{\|X_L\|_2}\ \Rightarrow\ \frac{P}{\|P\|_2}
$$

along the full sequence. The sum-one partition $X/M$ has law $\mathrm{PD}(N)$. The mass $M=\sum_i X_i$ is taken after the rank limit. The finite-volume sum is always one. Whether $M=\rho$ almost surely at fixed $\beta$, or even whether its law is the same on every subsequence, remains open for $N\ge3$.

## Guide to the proof

- Sections 1–4 prove Theorems 2 and 3. For integer $N\ge2$, convergence of the pair moment to $\rho^2/(N+1)$ is equivalent to the full ranked law $\rho\,\mathrm{PD}(N)$. For real weights $\theta>0$ in the homogeneous torus model, a lower bound on visits by long arcs suffices for the independent $\mathrm{PD}(\theta)$ shape.
- Sections 5–8 prove the two-color estimates and identify the common magnetization radius.
- Sections 9–16 use a measured cube surface, two-color compressions and an estimate for exchange currents to control the directions of matrix averages.
- Sections 17–19 turn directional agreement into the visit bound (4a). A diagonal insertion in a spin-flip trace resolves the nonconstant modes on each long cycle. The remaining scale question is equivalent to maximal radius in the extreme components of every periodic local limit, with extremality taken in the translation-invariant zero-field pressure-maximizing face.
- Sections 20–21 compute the split–merge drift and give obstructions to two qubit arguments on general finite graphs and switch circuits.

## Reproducing the calculations

Use Python 3.8 or later with NumPy and Tectonic. Check the distributed files before recompiling because PDF creation timestamps may change.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -B verify.py
tectonic main.tex
```

Exact checks include Ewens weights, rerouting, stopped kernels, four-site traces with and without the diagonal insertion, exponent inequalities, short swap words, slab cancellation, color exterior products, field polynomials and pin circuits. Floating-point tests cover Fourier and replica calculations, phase and angular integrals, sampled matrix compressions and a qutrit surface measurement. The estimates in growing volumes and the convergence theorems are analytic.

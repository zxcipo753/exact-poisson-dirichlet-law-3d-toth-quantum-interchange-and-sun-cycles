# The exact Poisson–Dirichlet law PD(2) for macroscopic cycles in the three-dimensional Tóth quantum interchange process and SU(N) characterizations

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

For the three-dimensional Tóth quantum interchange process of cycle weight two on periodic cubes at sufficiently large fixed exchange time $\beta$, the ranked cycle lengths divided by the volume converge in law to $2m\,\mathrm{PD}(2)$. Here $m$ is the right zero-field derivative of the spin pressure. The theorem identifies the scale and leaves strict positivity of $m$ to a separate ordering result. If $m=0$, the limit is the zero partition.

## Results and hypotheses

- **Theorem 1** holds along all integer side lengths. At positive mass, the normalized pair moment is $1/3$, compared with $2/3$ for $\mathrm{PD}(1/2)$. The proof uses a local resampling identity and requires no uniqueness assumption for split–merge.
- **Theorem 2** bounds the limsup of the expected sum of squared volume fractions by $(1-Na_-)^2/(N+1)$ for integer weight $N\ge2$. Here $a_-$ is the left pressure derivative for a field on one color. Convergence of the moment to this bound is equivalent to the full ranked law $(1-Na_-)\,\mathrm{PD}(N)$. For $N\ge3$, both saturation and positivity remain open in this paper.
- **Theorem 3** identifies each subsequential law under the spatial arc estimate (4) as $MP$, where $P$ has law $\mathrm{PD}(\theta)$ independently of $M$. For integer weights at least two, the two-point estimate (7) suffices. The paper does not establish (4) for all real weights.
- **Sections 9 and 10** compute the nonzero quadratic drift of the reciprocal law for $\theta\ne1$ under uniform split–merge, and give a five-wire counterexample at weight five. Repetitions rule out every finite weight-dependent constant in the stated next-pin inequality on general switch circuits for $\theta>4$. The lattice dynamics and weights three and four are separate questions.

## Reading the proof

Sections 1–4 use color symmetry, a change of the initial clocks and a Fourier comparison on individual cycles. Sections 5–8 prove the spatial and pressure estimates needed for the two-color lower bound. The introduction identifies the sources of those methods. The argument includes the required estimates and uses no unrefereed preprint theorem as a premise.

## Reproducing the calculations

Run the following from the repository directory with Python 3.8 or later, NumPy and Tectonic installed. Check the distributed files before recompiling, since a fresh PDF may have a different creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -B verify.py
tectonic main.tex
```

The checks enumerate Ewens weights through seven labels, a four-site rerouting with a spectator, small color traces, four-wire stopped kernels, and the five-wire obstruction with a two-stage example. Fourier diagonalization and sample replica matrices use floating-point tolerances. The script does not check the thermodynamic limits, spatial estimates or harmonic argument.

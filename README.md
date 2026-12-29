# Half entropy for partially hyperbolic quantum maps with neutral center

**Qian Peng** (corresponding author, qianpeng@student.unimelb.edu.au) and **Peiwei Wu**  
December 29, 2026

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Result

Fix a smooth partially hyperbolic symplectomorphism $f$ of a compact quantizable Kähler manifold and a smooth unitary Berezin–Toeplitz graph quantization $U_N$ with full classical symbol. Assume uniform subexponential growth of the center derivative in both time directions. Every quantum limit $\mu$ of normalized states with $\|(U_N-z_N)v_N\|=o(1/\log N)$, $|z_N|=1$, satisfies

$$
h_\mu(f)\ \ge\ \frac12\int_X \log\left|\det(Df_x|_{E^u_x})\right|\,d\mu(x).
$$

The inequality concerns the whole limit, including nonergodic limits. Under the center assumption, the integral counts all positive exponents with multiplicities. For arbitrary unit vectors averaged over $L_N\sim K\log N$ iterates, Theorem 2 gives the same lower bound with $\dim E^u/(2K)$ subtracted.

## Reading guide

- **Sections 2–4** derive the graph amplitude from unitarity, integrate a chain using forward and backward coordinates, and pass from positive observations to metric entropy. The block length stays fixed during the quantum limit. The proof allows unequal unstable rates and unbounded subexponential center growth.
- **Section 5** constructs a nonlinear map of the four-torus. The center derivative grows linearly. Variation of the top exponent on an invariant torus rules out a $C^1$ diffeomorphic conjugacy to an Anosov map times a uniformly neutral map.
- **Section 6** compares the exact coherent kernel of a cat map times a shear with its absolute integral over block interfaces. With bounded symplectic frames and inverses, the loss in the supremum is subexponential in $n$ precisely for $o(n)$ blocks.
- **Appendices A and B** treat one cubic insertion at zero coupling and the complex Gaussian identities used in the finite checks.

## Reproduction

From this directory run

```sh
tectonic main.tex
python3 verify.py
```

The manuscript has an inline bibliography. The Python program uses only the standard library. Its 1,484 checks in 70 groups use rational or Gaussian rational arithmetic. The printed logarithms illustrate the growth of the absolute-kernel ratio and do not determine any pass or fail decision.

| Check functions | Finite examples covered |
| --- | --- |
| `gaussian_checks`, `check_composition` | Symplectic frames, a singular position projection, normal projections, complex Schur complements and fourth powers of coherent amplitudes |
| `absolute_checks`, `ratio4` | Covariance identity, shear determinant, exact ratios for selected subdivisions and frames |
| `cubic_checks` | Affine matching, inverse Hessian and mean bounds, cubic and sixth moments |
| `geometry_checks`, `coupled_checks` | Kähler metric, integral periods, lattice pairing, cutoff and cone margins, derivatives and center transport on the invariant torus and over a base two-cycle |
| `mixed_checks`, `multirate_checks`, `check_endpoint` | Weighted derivatives and Jacobians in short chains, including both Schur integrals for a six-dimensional rational linear model with two distinct unstable rates |
| `strip_checks`, `entropy_checks` | A noncommuting positive partition, sampled unit phases, strip value and derivative, and conditional entropy for finite probability laws |

The six-dimensional test uses local matrices with expanding factors 4 and 2. It is separate from the integral linear example in the introduction. The uniform analytic estimates, invariant bundles, interpolation, and limiting entropy arguments are proved in the manuscript. The script provides no proof-assistant certification.

## Related work

The [linear cat-map preprint](https://doi.org/10.5281/zenodo.25706274) treats exact Weyl covariance. The [Anosov preprint](https://doi.org/10.5281/zenodo.25690664) treats Laplace quasimodes. In the [partially hyperbolic geodesic counterexample](https://doi.org/10.5281/zenodo.25724629), the center supplies extra positive exponents. The failed inequality there uses the full positive sum. That example leaves the strong unstable determinant bound undecided and does not give a converse for Toeplitz maps. No result from these preprints is assumed here.

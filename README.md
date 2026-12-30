# Half entropy for partially hyperbolic quantum maps with neutral center

**Qian Peng** (corresponding author, qianpeng@student.unimelb.edu.au) and **Peiwei Wu**  
December 29, 2026

[Manuscript source](main.tex) · [Finite checks](verify.py) · [First release](https://doi.org/10.5281/zenodo.25734476)

The expanded manuscript is in `main.tex`. The date and release identifiers refer to the first release. Its 20-page PDF predates the additional results below. If present, the first-release `main.pdf` is for reference only. Build the source for the current text and numbering.

## Entropy and spectral concentration

Let $f$ be a smooth partially hyperbolic symplectomorphism of a compact quantizable Kähler manifold. Use a smooth unitary Berezin–Toeplitz graph quantization $U_N$ with full classical symbol. Assume uniform subexponential growth of the center derivative in both directions. For any sequence of unit vectors with $\|(U_N-z_N)v_N\|=o(1/\log N)$ and $|z_N|=1$, every limit satisfies

$$
h_\mu(f)\ge \frac12\int_X \log|\det(Df_x|_{E^u_x})|\,d\mu(x).
$$

The bound concerns the whole measure. For arbitrary states averaged over $L_N$ iterates with $L_N/\log N\to K\in(0,\infty]$, subtract $k/(2K)$, where $k=\dim E^u$. For a dominated splitting as in (1.7), subtract also half the integral of the positive central Lyapunov sum. This correction vanishes when the center has only zero exponents almost everywhere for the limiting measure.

Under uniform neutrality, support on an arc of angular radius $A/\log N$ forces positive entropy for every fixed $A$ and the half bound for ergodic limits. In the coupled example the infimum of the limit entropies under this restriction is bounded above and below by decaying exponentials in $A$. Some sequences with residual $O(1/\log N)$ have zero-entropy limits.

## Reading guide

- **Sections 1–4** prove the entropy bounds. Each edge of a chain uses a backward prediction on the unstable space and a forward prediction in its complement. The complementary volume cancels part of the graph amplitude. Itinerary indicators are compressed on continuity sets of the limiting law. Section 4 also treats density matrices and tensor products.
- **Section 5** bounds residuals and the squared mass outside a spectral arc. A short observation gives a contraction to which a path estimate applies.
- **Sections 6–7** construct a nonlinear shear on a four-torus and rule out a differentiable product conjugacy with an Anosov and a uniformly neutral factor. An invariant quantum subspace yields equality in the half bound and in the window bound for $K=(2r+1)/\log((3+\sqrt5)/2)$, $r=0,1,\ldots$. The same map realizes the sharp residual constant for a zero-entropy limit. A trajectory visiting a fixed point and a three-cycle shows why the window and residual estimates cannot generally be strengthened by averaging componentwise bounds. Every nontrivial mixture of a fixed pair of zero-entropy limits is realizable below the mean of their optimal residual costs.
- **Section 8** gives an exact coherent-kernel subdivision criterion, first for a cat map times a shear and then along typical symplectic cocycles with integrable log norm. The ratio is subexponential exactly for a sublinear number of blocks.
- **Appendices A and B** treat derivatives at zero coupling for one cubic insertion and the complex Gaussian identities behind the finite checks.

## Reproduction

From this directory run

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 verify.py
```

The manuscript has an inline bibliography. The Python program uses only the standard library. Its 1,665 checks in 88 groups use rational or Gaussian rational arithmetic. The printed logarithms illustrate the growth of the absolute-kernel ratio and do not determine any pass or fail decision.

| Check functions | Finite examples covered |
| --- | --- |
| `gaussian_checks`, `check_composition` | Symplectic frames, a singular position projection, normal projections, complex Schur complements and fourth powers of coherent amplitudes |
| `absolute_checks`, `ratio4` | Covariance identity, shear determinant, exact ratios for selected subdivisions and frames |
| `cubic_checks` | Affine matching, inverse Hessian and mean bounds, cubic and sixth moments |
| `geometry_checks`, `coupled_checks` | Kähler metric, integral periods, lattice pairing, cutoff and cone margins, derivatives and center transport on the invariant torus and over a base two-cycle |
| `mixed_checks`, `multirate_checks`, `check_endpoint` | Weighted derivatives and Jacobians in short chains, including both Schur integrals for a six-dimensional rational linear model with two distinct unstable rates |
| `strip_checks`, `entropy_checks` | A noncommuting positive partition, sampled unit phases, strip value and derivative, and conditional entropy for finite probability laws |
| `dominated_checks` | Ellipsoid volume, variation of edge weights, four cancelling runs with an additional identity plane |
| `mixture_checks` | Three-cycle, derivative traces, weighted contraction, sample window energy and separation estimates |
| `window_checks` | Short-period congruences, visit fractions and discrete path energy |
| `shear_checks` | The midpoint covariance and the first three powers of a cubic shear monomial |

The six-dimensional test uses local matrices with expanding factors 4 and 2. It is separate from the integral linear example in the introduction. The uniform analytic estimates, invariant bundles, interpolation, and limiting entropy arguments are proved in the manuscript. The script provides finite regression tests only. In particular it does not establish a uniform estimate, a spectral limit, or sharpness.

## Related work

The [linear cat-map preprint](https://doi.org/10.5281/zenodo.25706274) treats exact Weyl covariance and gives an exponent-by-exponent window bound for that setting. The [Anosov preprint](https://doi.org/10.5281/zenodo.25690664) treats Laplace quasimodes. The [negative-curvature paper](https://doi.org/10.5281/zenodo.25673796) develops the short-observation method for residuals and spectral windows. In the [partially hyperbolic geodesic counterexample](https://doi.org/10.5281/zenodo.25724629), the center supplies extra positive exponents. The failed inequality there uses the full positive sum. That example leaves the strong unstable determinant bound undecided and does not give a converse for Toeplitz maps. No result from these preprints is assumed here.

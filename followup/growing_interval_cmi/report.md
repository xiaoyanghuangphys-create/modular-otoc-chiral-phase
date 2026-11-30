# Is the one-dimensional boundary marginal approximately Markovian?

**Yes for every fixed finite strip width in this gapped free-fermion Chern insulator.** For three consecutive full-width intervals of lengths $\ell,k\ell,\ell$, the von Neumann conditional mutual information $I_\ell(k)$ tends to zero for every fixed $k>0$. The proof uses the saturation of the interval entropy after subtracting its extensive term. The numerics determine how the limit is approached. Changing the Hamiltonian within the same Chern phase changes the decay from exponential to several distinct algebraic behaviors. [Fixed-width proof](theory.md) · [Predictions recorded before the runs](predictions.md)

## Which exponent must exceed two?

Chen and Grover call a fixed point spatially Markovian when the CMI vanishes upon removing the cutoff at fixed physical lengths. Their large-aspect-ratio expression, with the lattice spacing set to one, is $I_\ell(k)\simeq k^{-2}g(k\ell)$ for $k\gg1$. If $g(x)\propto x^{-p}$, any $p>0$ gives a vanishing growing-interval CMI. The exponent $p+2$ governs the decay with buffer length when the end intervals are held fixed. Newsom and Levin give a different Gaussian model in which $p=2$ occurs. [Chen and Grover, Eq. 1](https://arxiv.org/html/2610.11235v1) · [Newsom and Levin, Eqs. 13–16](https://arxiv.org/html/2610.12929v3)

Here “boundary” means the rows adjacent to an entanglement cut of the infinite-plane ground state. A physical open edge with its own occupied gapless band defines a different state. The intervals $A,B,C$ contain all $W$ retained rows. Sites outside these intervals are traced out. This differs from the previous calculation, which conditioned a fixed microscopic boundary cell against the entire exterior. A single retained row, $W=1$, is the literal one-dimensional row marginal. Wider ribbons retain more of the boundary degrees of freedom. The limit taken here holds $W$ fixed in lattice units. The result leaves open scaling with a simultaneously increasing strip depth and the case of a general interacting chiral phase. [Earlier half-plane geometry](../half_plane_otoc/report.md)

## Predictions and numerical results

At width two the isotropic occupation bands touch 0 and 1 quartically at $m=-0.5$ and to eighth order at $m=-1$. We predicted matching growing-interval powers and exponential decay at regular masses. As a further test we used a quadratic contact at $m=-1$, obtained by changing the coefficient $a_x$ of $\sin k_x\,\sigma_x$ from 1 to 0.7. All three examples have the same Chern number. The controls include one-row strips, a regular chiral representative at $m=-1.5$, and the topologically trivial isotropic mass $m=2.5$. [Band contact analysis](../noiseless_boundary_markov/sections/spectral.md) · [Direct control measurements](methods_dense.md)

For $k=1$, the latest factor-of-two comparisons at $W=2$ give the following results. The exponent is $p_{\rm eff}=\log_2[I_{\ell/2}(1)/I_\ell(1)]$. All CMIs are in nats.

| $m$ | $a_x$ | Contact | Largest $\ell$ | $I_\ell(1)$ | $p_{\rm eff}$ |
|---:|---:|---|---:|---:|---:|
| −1 | 0.7 | Quadratic | 192 | $1.28\times10^{-7}$ | 2.005 |
| −0.5 | 1 | Quartic | 256 | $3.20\times10^{-11}$ | 3.988 |
| −1 | 1 | Eighth order | 256 | $2.54\times10^{-16}$ | 7.895 |

The quadratic example addresses the proposed threshold directly. Even $g(x)\sim x^{-2}$ gives a spatially Markovian scaling limit here. The proof establishes vanishing CMI independently of the numerical evidence for these particular powers. [Growing-interval data](data/doubling.csv)

![Growing CMI, doubling exponents, finite aspect ratios and regular strips](scaling.png)

The upper left panel shows absolute CMI at $k=1$. The upper right shows the exponent from each pair $\ell/2,\ell$. Dashed horizontal lines give the contact orders. The lower left shows the measured $k=2,4$ to $k=1$ ratio divided by its parameter-free prediction, using the same colors as the upper panels. The lower right uses a logarithmic vertical axis and linear length axis to display exponential tails. Only points passing the double-precision convergence checks are shown for regular strips.

The regular $m=-1.5, W=2$ strip gives $9.18\times10^{-12},\ 6.35\times10^{-20},\ 6.56\times10^{-36}$ nats at $\ell=16,32,64$ for $k=1$. Its windowed rates $-\Delta\log I/\Delta\ell$ are 1.18, 1.17 and 1.15 over $[16,24]$, $[24,32]$ and $[32,48]$. One-row strips at all three chiral masses also have exponential bounds. This distinction matters if “boundary” means literally one layer.

Increasing the width from 2 to 6 changes the amplitudes at matched $\ell=32,k=1$. The quartic case goes from $1.24\times10^{-7}$ to $1.08\times10^{-7}$ nats, and the eighth-order case from $1.91\times10^{-9}$ to $1.56\times10^{-9}$ nats. Widths 3 and 4 give similar finite-length trends. Larger retained widths reach the direct-entropy uncertainty floor earlier, limiting the inference about their exponents. [Width scan and resolution limits](methods_dense.md)

## Aspect ratios and the scaling function

For a translation-invariant strip, let $S(n)$ be the interval entropy. The identity $I_\ell(k)=2S((k+1)\ell)-S(k\ell)-S((k+2)\ell)$ is exact. If $S(n)=sn+e-Dn^{-p}+o(n^{-p})$, all aspect ratios share the same $D$ and power, and

$$
I_\ell(k)\sim D\ell^{-p}H_p(k),\qquad
H_p(k)=k^{-p}+(k+2)^{-p}-2(k+1)^{-p}.
$$

This gives a test of the shape through $I_\ell(k)/I_\ell(1)$ without fitting an amplitude. The large-$k$ reduction is $H_p(k)\sim p(p+1)k^{-(p+2)}$. Using the full expression matters for $k=1,2,4$. [Derivation and borderline case](theory.md)

The quartic strip at $\ell=128$ gives $I(2)/I(1)=0.04736$ and $I(4)/I(1)=0.001685$. The predicted ratios are $0.04701$ and $0.001665$. The eighth-order strip at the same length is still 7.4% and 10.3% above its predictions. Its doubling exponents increase from 6.46 at $\ell=32$ to 7.90 at $\ell=256$ for $k=1$, reaching 7.96 for $k=4$ at $\ell=128$. The direction of drift and the shape support the predicted eighth power, with appreciable finite-length corrections. At the quadratic contact, the $k=2,4$ ratios already agree to within 0.6% at $\ell=80$. [Finite-ratio data](data/aspect_ratios.csv)

As a separate check of the large-buffer expression, hold $b=k\ell=192$ fixed and vary $k$ up to 16. Relative to its $k=1$ value, $k^2 I_{b/k}(k)$ is predicted to scale as $k^{p+2}H_p(k)/H_p(1)$. At $k=16$ the measured-to-predicted ratios are 0.996 for the quartic strip and 0.983 for the eighth-order strip. The substantial finite-$k$ variation is visible even at this buffer. [Matched-buffer comparison](data/matched_buffer.csv)

Single-column curvature provides another way to see the two-power difference. To suppress oscillations between contact momenta, average $d(j)$ over $n\le j<n+n/8$ and compare the averages at $n=256$ and $512$. The resulting exponents are 3.99, 5.99 and 9.94 at the quadratic, quartic and eighth-order contacts, approaching $p+2$. [Curvature measurements](data/curvature_exponents.csv)

Joint log-space fits across $k=1,2,4$ illustrate the finite-length uncertainty. For $\ell\ge64$, fitting the entropy correction to $-Dn^{-p}$ gives $p=3.986$ and $7.866$ in the two isotropic cases. Allowing an extrapolation length $s_0$ in $-D(n+s_0)^{-p}$ gives $4.000$ and $8.066$. The reported doubling exponents use just two measured values. The fit variation is a sensitivity check on extrapolation, without a statistical confidence interpretation. [Fit windows and residuals](data/power_fits.csv)

## How the small numbers were checked

1. **Direct entropies.** We diagonalized the fermion correlation matrix for each required interval on two parent momentum grids and checked the entropy against a second eigensolver and particle–hole symmetry. Subtraction of three extensive entropies eventually loses the signal. Signed values and numerical allowances are archived for every point. [Direct method and data](methods_dense.md) · [Gaussian entropy construction](https://arxiv.org/abs/cond-mat/0212631)
2. **Positive integral.** We also computed the elementary CMI $d(n)$ of two single columns separated by $n$ columns from the conditional cross covariance in a log-determinant integral. The growing-interval CMI is exactly the positive sum $\sum_{i,j=0}^{\ell-1}d(k\ell+i+j)$. This evaluation avoids subtracting extensive entropies. A scalar chain with known finite-interval eigenvalues provides an independent normalization and indexing test. [Algorithm and convergence criteria](methods_positive.md) · [Scalar regression](../../tests/test_growing_interval_cmi.py)
3. **Extended precision.** For the isotropic exceptional cases we recomputed the parent Fourier coefficients and conditional covariances in higher precision, changed the parent grids and integration rules, and compared overlapping length ranges. The two longest eighth-order runs use independently chosen parent grids, quadrature rules and covariance bandwidths of 80 and 96 columns. Their CMIs differ by at most 0.45% over the full archive. At $k=4,\ell=128$, the fine result is $7.21\times10^{-19}$ nats. The corresponding coarse-to-fine difference across the quartic archive is at most 1.01%. These comparisons measure numerical sensitivity; the much larger eighth-order finite-length drift controls the interpretation of its exponent. [High-precision algorithms and reproduction](precision.md)

The [analysis script](analyze.py) regenerates the figure, [doubling exponents](data/doubling.csv), [finite-ratio comparisons](data/aspect_ratios.csv), [matched-buffer tests](data/matched_buffer.csv), [single-column exponents](data/curvature_exponents.csv) and [joint fits](data/power_fits.csv) from the archived numerical tables. Run `python3 followup/growing_interval_cmi/analyze.py` from the repository root. The three method notes give commands to regenerate the numerical inputs. The extended-precision driver requires GCC with libquadmath. The other calculations use the repository’s pinned Python dependencies.

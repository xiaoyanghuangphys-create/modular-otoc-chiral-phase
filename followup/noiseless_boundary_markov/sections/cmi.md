## Whole-exterior boundary CMI

The core contains both orbitals of the site at the left edge, $A=(0,0)$. The buffer is the graph-distance ball of radius $\ell$ with $A$ removed. The exterior contains every remaining strip site. The local Hilbert-space dimension is $d_A=4$. All entries use nats.

### Matched profiles and the order of limits

Each of the five masses supplies its own occupied-band covariance on the same periodic $192\times240$ parent mesh. All use the same covariance convention, graph distances, marginal construction and error rule. In the table $W=64$ through radius 48. At radii 56 and 64 the width is 96. “C” denotes a censored direct estimate at the common $10^{-11}$-nat resolution threshold. A dash denotes an unmeasured combination. Independent positive bounds below provide additional information on censored values.

| $\ell$ | $m=-1.5$ | $m=-1$ | $m=-0.5$ | $m=+2.5$ | $m=+3$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 3.353e−6 | 4.815e−6 | 1.412e−4 | 1.319e−4 | 5.629e−6 |
| 16 | 3.214e−10 | 4.057e−8 | 9.811e−7 | 5.907e−7 | 8.562e−10 |
| 18 | 3.400e−11 | 1.904e−8 | 5.055e−7 | 1.625e−7 | 1.005e−10 |
| 20 | C | 9.564e−9 | 3.020e−7 | 4.533e−8 | 1.189e−11 |
| 24 | C | 2.815e−9 | 1.360e−7 | 3.646e−9 | C |
| 30 | C | 5.950e−10 | 5.373e−8 | 8.818e−11 | C |
| 36 | C | 1.598e−10 | 2.545e−8 | C | C |
| 40 | C | 7.355e−11 | 1.655e−8 | C | C |
| 44 | C | 3.606e−11 | 1.125e−8 | — | — |
| 48 | C | 1.862e−11 | 7.902e−9 | — | — |
| 56 | — | C | 4.233e−9 | — | — |
| 64 | — | C | 2.462e−9 | — | — |

At $\ell=16$, the $m=-1.5$ value is 126 times smaller than at $m=-1$ and 3,050 times smaller than at $m=-0.5$. The equal-gap trivial control $m=+2.5$ exceeds $m=-1.5$ by a factor of 1,840 here. At $m=-0.5$, CMI crosses below this trivial control near radius 10 and back above it near radius 14. An equal spectral gap or a common Chern number leaves both the magnitude and crossover undetermined.

The fixed-strip scans use $W=4,8,12,20,32$. At radius 16, increasing $W$ from 4 to 8, 12, and 20 gives $8.03\times10^{-9}$, $1.32\times10^{-7}$, $4.45\times10^{-7}$ and $5.90\times10^{-7}$ for $m=+2.5$. For $m=-1$ these values already lie between $4.06$ and $4.40\times10^{-8}$. At radius 64 the $m=-0.5$ signals for $W=4,8,12$ are $2.86,2.48,2.46\times10^{-9}$. For these strips the buffer includes portions of both entanglement boundaries. The wide-strip profile keeps $W-\ell\ge16$ through radius 48 and $W-\ell\ge32$ for the two largest radii. No graph ball wraps.

![Resolved CMI on two fixed strips and on wide strips, on linear and logarithmic radius axes. The dotted line marks the direct numerical threshold.](figures/cmi_matched.png)

**Width, circumference and parent checks.** At $W=64,\ell=40$ and $m=-0.5$, widening to 96 changes CMI by $1.26\times10^{-13}$. On the $256\times336$ parent the change is $1.78\times10^{-11}$ (0.11%). The largest change among the separate $96\times240$ and $192\times144$ comparisons is $1.62\times10^{-10}$ (0.98%). At $m=-1$, the corresponding three changes are $1.10\times10^{-13}$, $1.08\times10^{-13}$ and $7.38\times10^{-14}$. The signed candidate signal at this radius, $-2.53\times10^{-13}$, is comparable to its width dependence and has no direct resolution. At radius 64, $m=-0.5$, $W=96$, the larger parent gives $2.4795\times10^{-9}$, a 0.72% shift, and the $W=80$ result on the original parent differs by $6.30\times10^{-14}$. Parent-size changes are measured discretization diagnostics.

At fixed $W=4$, $m=-0.5$, radius 40, the periodic and half-step-twisted meshes give $(1.813,1.985)\times10^{-8}$ at circumference 96, $(1.917,1.921)\times10^{-8}$ at 240, and $(1.919,1.920)\times10^{-8}$ at 336. For $m=-1$, both twists give $9.11$–$9.12\times10^{-11}$ on all three meshes. For $m=-1.5$ all six direct values are below threshold. A single deterministic sampled momentum cannot account for the converged slow signal. Twisting removes it from a finite mesh while retaining nearby momenta as the circumference grows.

**Deformations.** At $W=64,\ell=20$ the masses $-1.10,-1.02,-0.98,-0.90$ give $3.35\times10^{-10}$, $6.94\times10^{-9}$, $1.24\times10^{-8}$ and $4.90\times10^{-8}$. At $-1.8$ proximity to the bulk transition gives $5.31\times10^{-6}$. The same-Chern anisotropy $a_x=0.7$ yields $2.33\times10^{-6}$ at $-1.5$ and $5.50\times10^{-6}$ at $-1$. At $a_x=1.1$ the values are $4.66\times10^{-11}$ and below threshold. Reflection of $\sin k_y$ preserves the resolved isotropic CMI to numerical precision. These scans include finite-distance crossover regions.

### Conditional-increment algorithm and validation

For $S=AB_\ell$, either $Q_X=C_X$ or $I-C_X$, and the inclusion $E$ of the two core orbitals, define $M_X=E^\dagger(t+Q_X)^{-1}E$. The principal-minor identity gives $\det M_X=\det(t+Q_{X\setminus A})/\det(t+Q_X)$. Integration of the scalar binary entropy representation for both signs yields $\eta_\ell=\int_0^\infty dt\sum_\pm(\log\det M_R^\pm-\log\det M_S^\pm)$. Terms linear in the occupation cancel because the common marginal fixes $C_A$. Schur complementation gives $M_R\succeq M_S$ and the displayed sign. Equivalently $\eta_\ell=\Delta S_S-\Delta S_R$ with $\Delta S_X=S(X)-S(X\setminus A)$.

1. Fourier transform the occupied Bloch projector in $x$. Diagonalize each $2W\times2W$ cylinder block at fixed $k_y$ and average its core spectral matrix weights.
2. Inverse transform both momenta and restrict the covariance to the sites of the one-sided diamond. The antiunitary $\sigma_z R_y K$ fixes a real basis of even and imaginary-odd $y$ pairs with an additional orbital phase. Diagonalize this real symmetric matrix and rotate the two core coordinates back to their physical basis. When $W>\ell$, all those widths share the identical local matrix on a fixed parent.
3. Compute $tM=\sum_j[t/(t+\lambda_j)]w_j$ for particles and the complementary expression for holes. Use 16-point Gauss–Legendre quadrature on each interval of width 3 in $\log t$ from $-48$ to 0. Repeat at order 10. Below $t=e^{-48}$ the total omitted area is bounded by $4e^{-48}(49+e^{-48})$. Above 1, set $y=1/t$ and integrate through $y=0$. Cancel $I-yQ_A$ symbolically in $tM$ and evaluate the residual determinant with log1p.
4. Archive signed integrals and both conditional increments. Define a numerical allowance as the maximum of $10^{-11}$, eight times the order discrepancy, twice the particle/hole discrepancy, and twice the integrated negative mass on the log panels. Particle-hole equality was checked on these models and meshes. Keep direct points strictly above this allowance. Add the maximum observed absolute width, mesh or twist change from the specified comparisons for the displayed diagnostic intervals. These are empirical allowances without an interval-arithmetic guarantee. The full reproduction uses a two-orbital real symmetric matrix of dimension 8,450 at radius 64. One such matrix occupies 545 MiB, with additional eigenvector and divide-and-conquer workspace. On the two $m=-0.5$ parents, constructing and solving the radius-64 local problem took 116 and 143 seconds respectively with one BLAS thread. Additional widths reuse that local solve.

The old complex-covariance algorithm on $96\times144$, $W=44$, reproduces $9.565\times10^{-9}$, $5.95\times10^{-10}$ and $7.35$–$7.37\times10^{-11}$ at 20, 30 and 40 across coordinate orderings. A fresh real-axis interlacing calculation at 40 gives $7.3734\times10^{-11}$, against $7.3625\times10^{-11}$ from the new log-resolvent on the same local measure. On eleven matched $W=4$ controls the methods differ by at most $1.14\times10^{-13}$. Interlacing's analytic omission allowance at its $10^{-15}$ endpoint cutoff is $1.43\times10^{-13}$ for CMI. Independent direct entropies on $12\times18,W=4$ pass the $4\times10^{-11}$ comparison for twists $0$, $1/2$, and $0.173$.

All 1,394 planned production rows completed. In the wide-strip profile, 71 of 90 direct values clear the allowance and have independent parent checks. The other 19 are censored. Two clean six-row smoke runs agreed exactly and the three direct-entropy checks agree within $3.57\times10^{-13}$. On the 605 main-grid rows, the largest spurious CMI increase with increasing radius is $3.97\times10^{-14}$. At unchanged local ball the largest decrease on adding strip width is $1.77\times10^{-13}$. Both lie below the numerical allowance. Occupation excursions, signed negative panel mass and absolute quadrature changes are recorded independently in the [validation inventory](data/cmi_validation.json).

### Positive finite-system bounds below the direct floor

A spatial tail of the full resolvent bounds the entropy difference at each $t$. Write $K=t+Q_R$, $X=K^{-1}E$, and let $Z$ be the extension by zero of $(K_S)^{-1}E$ to $R$. Galerkin orthogonality yields

$$\Delta=M_R-M_S=(X-Z)^\dagger K(X-Z).$$

The matrix on the right is minimal in Loewner order among all trial columns supported in $S$. Put $F=tX$, $T=F_{R\setminus S}^\dagger F_{R\setminus S}$, $H=M_R^{-1/2}\Delta M_R^{-1/2}$, and

$$L=\operatorname{tr}[(tM_R)^{-1}T],\qquad U=(1+t)L/t.$$

The lower estimate $tI\preceq K$ gives $\operatorname{tr}H\ge L$. Testing with the truncation $P_S X$ and using $K\preceq(1+t)I$ gives $\operatorname{tr}H\le U$. Thus $D=-\log\det(I-H)\ge L$. When $U<1$, the product inequality $\det(I-H)\ge1-\operatorname{tr}H$ gives $D\le-\log(1-U)$. Two further universal estimates are

$$D\le2\log(1+1/t),\qquad D\le\operatorname{tr}(M_S^{-1}\Delta)\le[(1+t)/t]^2\operatorname{tr}T.$$

Taking the smallest available upper estimate at each $t$ and integrating gives finite-system inequalities in exact arithmetic. For each $k_y$ we form distinct occupied and empty Fourier-spinor factors restricted to the strip. Their left singular vectors and squared singular values give the eigensystems of the particle and hole compressions independently. We multiply by $t/(t+\lambda)$, inverse transform in $k_y$, and sum positive spatial Gram matrices over the exterior. The lower integral uses zero for the omitted segment at small $t$. The upper includes the integral majorant of the universal cap. The CSVs report separate orders 8 and 12, a denser order-14 mesh, different low-$t$ endpoints, LAPACK drivers and two parent geometries. Upper estimates vary more than lower estimates because their pointwise minimum has kinks. Very deep generic lower estimates depend on SVD accuracy.

| $W=64$, $192\times240$ | $m=-1.5$ upper | $m=-1$ lower | $m=-0.5$ lower |
|---:|---:|---:|---:|
| $\ell=40$ | 7.69e−13 | 5.11e−12 | 1.57e−9 |
| $\ell=48$ | 1.79e−13 | 1.29e−12 | 7.42e−10 |
| $\ell=64$ | 4.16e−14 | 1.39e−13 | 2.39e−10 |

The table uses the denser quadrature and QR-iteration SVD. At radii 40 and 48 the divide-and-conquer SVD with order 12 gives candidate upper estimates $8.06\times10^{-13}$ and $1.54\times10^{-13}$. On $256\times336$ the denser evaluation gives $7.69\times10^{-13}$ and $1.64\times10^{-13}$. This supplies a matched finite-system separation even where the generic direct CMI is censored. The row at 64 reaches the opposite side of the strip. Machine evaluation of the bounds lacks certified rounding control. Model-dependent variations among ultratiny lower estimates preclude reliable exponents for the generic tail.

![Integrated lower (dashed) and upper (solid) resolvent-tail estimates for the three chiral masses. Shading spans the two estimates.](figures/cmi_enclosures.png)

### Slopes, held-out predictions and finite-grid envelopes

For adjacent resolved radii we propagate both endpoint intervals into $\log(\eta_1/\eta_2)$ and invert only positive slope bounds. At $m=-1.5$ the last direct pair 16–18 gives $\xi_{\rm eff}=0.890$ with diagnostic interval $[0.760,1.03]$. At $m=-1$ it grows from 2.64 (16–18) to 5.15 (36–40), where the interval is approximately $[4.06,6.87]$. At 44–48 the point estimate is 6.05 and its upper endpoint becomes infinite. At $m=-0.5$ the 36–40 estimate is 9.30 with interval approximately $[9.05,9.55]$, and the 56–64 pair gives 14.76 with interval $[14.29,15.27]$. The corresponding effective powers near the last two windows are about 4.08 and 4.06.

Fit each model by least squares on $\log\eta$ with free intercept and hold back the last two resolved radii in each window. The exponential-times-power fit leaves both coefficients free. The stretched fit profiles $0.05\le\beta\le2$ in $A\exp(-b\ell^\beta)$. The table gives root-mean-square held-out log errors (one unit corresponds to a factor $e$). The prediction excludes both held-out points.

| $m$ | Training radii, endpoints | Held out | Exponential | Power | Exponential × power | Stretched |
|---:|---:|---:|---:|---:|---:|---:|
| −1.5 | 8–14 | 16,18 | .147 | 1.250 | .030 | .054 |
| −1 | 8–40 | 44,48 | 1.882 | .219 | .120 | .118 |
| −1 | 20–40 | 44,48 | .616 | .111 | .021 | .007 |
| −0.5 | 8–48 | 56,64 | 3.084 | .744 | .899 | .851 |
| −0.5 | 20–48 | 56,64 | .877 | .037 | .050 | .074 |
| +2.5 | 8–27 | 30,33 | .253 | 2.297 | .002 | .047 |
| +3 | 8–16 | 18,20 | .117 | 1.477 | .002 | .020 |

The late window for $m=-0.5$ predicts a power law considerably more accurately than a single exponential. For $m=-1$, the stretched fit from radius 8 reaches the lower search boundary $\beta=0.05$ and effectively approximates a power over the accessible range. Short-window rankings for $m=-1.5$ and the trivial controls favor an exponential with algebraic prefactor. The fit files retain signed residuals for both test points, training errors, parameters, several starting radii and numerical floors multiplied by 0.3, 1, and 3. Finite-sample fits leave the true asymptotic form open.

For the prefactor $2\log 4$, the resolved-only wide-strip envelopes through 40 are $0.724,1.651,2.113,1.295,0.782$ in the mass order of the first table. The candidate's last resolved radius is 18. Including all sampled upper estimates gives $1.395,1.651,2.113,1.519,1.519$. Doubling the prefactor changes these to $1.362,1.605,2.039,1.480,1.480$. For a censored point we use the empirical direct upper $\max(0,\eta)+\epsilon$ or, where tighter, 1.2 times the largest independently evaluated positive upper estimate at that width and radius. The factor 1.2 is a sensitivity allowance. All sampled upper estimates at these radii lie below the prefactor. The files record controlling radii, censored counts and exclusions. Finite sampling and floating-point systematic errors limit the interpretation of these lengths.

![Local inverse slopes and powers, the resolved-grid envelope, and twist dependence of the slow tail. Shading uses observed deterministic changes.](figures/cmi_scales.png)

### Which resolvent scales carry the CMI?

On a logarithmic axis the area density of each sign is $tD_\ell^\pm(t)$. The measured median $\log t$ on the $W=64$ strip migrates rapidly toward smaller $t$ for the two endpoint-singular masses. At the candidate and trivial controls the drift is modest throughout their resolved windows.

| $m$ | Median at $\ell=8$ | Median at 16 | Median at 40 | Fraction from $t<e^{-12}$ at 16 |
|---:|---:|---:|---:|---:|
| −1.5 | −1.28 | −3.81 | C | .056 |
| −1 | −10.09 | −14.98 | −20.02 | .893 |
| −0.5 | −3.24 | −13.87 | −18.48 | .673 |
| +2.5 | −3.02 | −3.29 | C | .015 |
| +3 | −3.77 | −4.09 | C | .057 |

At $m=-0.5$, reducing the width to 4 increases the fraction below $e^{-12}$ from 0.057 to 0.136 at radius 8 and from 0.673 to 0.862 at 16. At radius 40 the fraction is 0.9998 at both widths. For $m=-1$ it is already about 0.9 at radius 16 on both widths. Machine residuals can push a normalized integral fraction slightly above one near the floor, e.g. 1.002 at $m=-1,\ell=40$. The signed data retain this effect. Fine-grid medians use trapezoidal accumulation at spacing 0.125 in $\log t$. Production quadrature separately saves signed panel integrals and 10%, 50% and 90% quantile brackets.

![Absolute log-scale resolvent density on three strip widths for each core and mass.](figures/cmi_width_integrands.png)

At $\ell=20$ the core trace weight of particle occupations $\lambda\le10^{-6}$ is 0.02463 on $R$ and 0.02441 on $S$ for $m=-1.5$. The corresponding weights are 0.09926 and 0.09421 for $m=-1$, and 0.07805 and 0.08454 for $m=-0.5$. Individual cumulative weights need not be ordered under inclusion. CMI aggregates the matrix resolvent and its logarithm. Combined with the inverse-transform tail calculation, the moving median connects slow CMI to the spatial reach of near-endpoint modes coupled to this boundary core. The data do not determine a unique dispersion exponent. Removing a single grid point leaves a continuum of nearby momenta, as illustrated by the twist comparison.

![Core-resolvent density on log t. Solid and dashed curves show particles and holes, normalized by the full signed CMI. The final panel integrates below a fixed t threshold.](figures/cmi_t_integrands.png)

For the generic candidate, a sufficient remaining estimate can be stated with the explicit positive bound above. Control the exterior Gram matrix of $F=t(t+Q_R)^{-1}E$ for both signs, uniformly in width and circumference, so that the integral over $t$ of the smallest of the stated upper bounds is at most $C_A e^{-\ell/\xi}$. A moving cutoff $t_*(\ell)$ with integrated estimates on either side also suffices. The measured small-$t$ suppression motivates this estimate. It remains open across all widths, radii and cores.

### CMI data and reproduction

Run these commands from the follow-up directory with NumPy, SciPy, pandas and Matplotlib. A completed production row is a resumable checkpoint. The main pass saves compressed local spectral matrices at radii 8, 20 and 40. Other radii are regenerated directly from the parent symbol.

~~~sh
python3 scripts/check_cmi_replay.py old --ordering swap --out data/cmi_old_replay_repeat.csv
python3 scripts/check_cmi_replay.py interlace
python3 scripts/run_cmi.py --stage quick
python3 scripts/run_cmi.py --stage main --save-marginals
for stage in size sizefill twist scan extended margin frontier; do
    python3 scripts/run_cmi.py --stage "$stage"
done
python3 scripts/cmi_brackets.py
python3 scripts/check_cmi_brackets.py
python3 scripts/cmi_integrands.py
python3 scripts/cmi_integrands.py --width-comparison
python3 scripts/analyze_cmi.py
python3 scripts/plot_cmi.py
python3 scripts/validate_cmi.py
python3 -m pytest -q tests/test_cmi_followup.py
~~~

Raw signed profiles and diagnostics are in [CMI scans](data/cmi_runs), [independent interlacing](data/cmi_interlacing.csv), and [size and resolution flags](data/cmi_resolution.csv). The [spatial enclosures](data/cmi_brackets) have [independent solver and mesh checks](data/cmi_bracket_checks.csv). The [local slopes](data/cmi_local_slopes.csv), [fit windows](data/cmi_fit_windows.csv), [resolved envelopes](data/cmi_grid_envelopes.csv) and [envelopes including limits](data/cmi_grid_envelopes_with_limits.csv) underlie the scale analysis. The [signed component densities](data/cmi_integrands.csv), [fine quantiles](data/cmi_t_quantiles_fine.csv), [quantile brackets](data/cmi_t_quantiles.csv) and [paired spectral weights](data/cmi_weight_comparison.csv) underlie the mechanism analysis.

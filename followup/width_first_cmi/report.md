# Does the CMI vanish when width goes to infinity first?

**For the full-depth rectangles, the total CMI diverges.** At any fixed finite $\ell$ and buffer $b=k\ell$, increasing the width gives

$$ I_W(\ell,b)=W\,\gamma(\ell,b)+\beta(\ell,b)+o(1),\qquad \gamma(\ell,b)>0. $$

The coefficient can be extremely small. In a moderate-width scan, the boundary term can dominate and make the CMI look nearly independent of $W$. The density $\gamma=\lim I_W/W$ vanishes as $\ell$ grows and has an exponential upper bound. These statements concern the gapped free-fermion QWZ plane and the stated entanglement-cut geometry. [Derivation and strict positivity at every finite buffer](theory.md)

## Width scans

We traced the infinite-plane lower-band state to three adjacent rectangles. Each contains all $W$ retained transverse rows. Their tangential lengths are $\ell,k\ell,\ell$. We increased $W$ at each geometry, using $k=1,2,4$, the three isotropic chiral masses and a same-Chern deformation. A separate calculation integrates over transverse momentum to obtain the infinite-width slope. The parent momentum grids were refined independently of the rectangle-size scan. All CMIs below use natural logarithms. [Finite rectangle algorithm and coverage](finite.md) · [Adjacent-width slopes](data/finite_slopes.csv)

At $k=1,\ell=4$ the extensive term is directly visible. The last two columns independently measure the CMI per added transverse row.

| Isotropic $m$ | $I_{32}$ | $I_{64}$ | $I_{128}$ | Slope $96\to128$ | Infinite-width $\gamma$ |
|---:|---:|---:|---:|---:|---:|
| -1.5 | 0.0049726 | 0.0101170 | 0.0204056 | 0.000160760 | 0.000160760 |
| -1 | 0.0049929 | 0.0099564 | 0.0198835 | 0.000155110 | 0.000155110 |
| -0.5 | 0.0290933 | 0.0594555 | 0.1201798 | 0.000948818 | 0.000948818 |

At $\ell=8,k=1$, the measured $96\to128$ slopes are $2.4016\times10^{-7}$, $3.3034\times10^{-7}$ and $1.91075\times10^{-5}$ nats/row at masses $-1.5,-1,-0.5$. At $\ell=12$ the slopes remain measurable at $W=48\to64$. At $\ell=16$ only the $m=-0.5$ slope is resolved in the widest direct difference. A small unresolved difference is compatible with a nonzero density. [Direct-slope and fiber comparisons, including numerical allowances](data/width_slope_checks.csv)

![Measured width dependence, CMI per row and signed boundary excess](width_scaling.png)

All four panels use $k=1$. The first panel compares raw rectangle measurements (symbols) with $W\gamma+\beta$ (lines). The second magnifies the shallow minimum at a longer buffer. The third shows the resolved bulk density. The fourth shows the magnitude of the per-boundary excess with filled and hollow symbols distinguishing its sign.

## Why the apparent plateau occurs

At $m=-1,\ell=12,k=1$, the raw CMI decreases from $9.10\times10^{-7}$ at $W=2$ to $6.01\times10^{-7}$ at $W=16$, then increases to $6.12\times10^{-7}$ at $W=32$. Adding rows changes $A,B,C$ together, so monotonicity of these finite-width readings is unnecessary. Far from the two strip edges, each additional row extends the same pair of interfaces separated by $b$. The small positive contribution per row eventually dominates. At $m=-1,\ell=16$, $I_{16}=1.144\times10^{-7}$ and $I_{32}=1.132\times10^{-7}$ nats. The separately estimated $W\gamma$ and $|\beta|$ have equal size near $W=4.3\times10^4$. This width is an extrapolation of the two limiting coefficients, far beyond the direct width scan. The balance changes rapidly with buffer length. [Crossover estimates](data/crossover_widths.csv)

There is a direct sign test. At fixed $\ell,b$, a transverse Fourier transform decomposes the width *density* into an average of one-dimensional fiber CMIs. In almost every fiber the longitudinal covariance at separation $b+1$ is nonzero. The positive log-determinant integral for that fiber's single-column CMI then has a strictly positive large-$t$ part. Summing those elementary CMIs and averaging over momentum proves $\gamma>0$, even at lengths beyond any of the numerical scans. [Proof and lower-bound calculation](theory.md) · [Positive bounds evaluated through $\ell=256$](data/lower_bound.csv)

## What decays with interval length?

Since the width-first limit of $I_W$ is already infinite at every finite $\ell$, it has no finite curve to fit. The density and the bulk-subtracted intercept answer two distinct scaling questions.

**Bulk CMI per row.** The equal-length intervals give the following densities and finite-window rates.

| $m$ | $\gamma(8,8)$ | $\gamma(16,16)$ | $\gamma(32,32)$ | Measured inverse length, $b=24\to32$ |
|---:|---:|---:|---:|---:|
| -1.5 | 2.402e-07 | 1.527e-12 | 1.689e-22 | 1.424 |
| -1.0 | 3.303e-07 | 2.647e-12 | 3.168e-22 | 1.421 |
| -0.5 | 1.911e-05 | 1.473e-08 | 1.721e-14 | 0.847 |

The rate here is $-\Delta\log\gamma/\Delta b$. For comparison, twice the minimum inverse correlation length of the parent projector is $2\log2=1.3863$ for $m=-1.5,-1$ and $2\log1.5=0.8109$ for $m=-0.5$. Those complex-momentum scales are benchmarks for a squared correlation. The finite-window rates do not determine a sharp asymptotic exponent. The analytic exponential bound uses purity in each one-dimensional fiber and exponentially small mutual information across a long buffer. [Density and resolution flags](data/bulk_density.csv) · [Windowed rates at all aspect ratios](data/density_rates.csv) · [Derivation](theory.md)

**Boundary excess.** Subtracting $W\gamma$ from a symmetric finite ribbon leaves an intercept $\beta$ from its two boundaries. We report half the intercept per boundary, with width drift and an empirical numerical allowance. This signed difference can change sign, so it has no direct conditional-information or recovery interpretation. For $k=1,m=-0.5$, the estimate changes from $-1.52\times10^{-5}$ nats at $\ell=8$ to $+6.62\times10^{-7}$ at $\ell=16$. It then falls to $4.98\times10^{-8}$ at $\ell=32$ and $3.52\times10^{-9}$ at $\ell=64$. For $m=-1$ it falls from $5.65\times10^{-8}$ at $\ell=16$ to $7.18\times10^{-10}$ at $\ell=32$. The respective last-doubling exponents for the magnitude are about 3.82 and 6.30. The width-excess argument proves that the intercept exists for each finite geometry. Its ultimate large-$\ell$ scaling is less certain than the bulk-density result. [Width-extrapolation diagnostics](data/excess_summary.csv)

## Interpretation and reproduction

The limits do not commute. Sending $\ell$ to infinity first gives zero for every fixed width. Sending $W$ to infinity first gives $+\infty$ for every finite $\ell$. The original Chen–Grover continuum test scales the lengths of regions in a one-dimensional state. Extending these particular regions to infinite transverse depth changes the length of their mutual interfaces as well. The conclusion does not settle the earlier half-plane problem with a fixed boundary core and a growing shield. [Fixed-width study](../growing_interval_cmi/report.md) · [Chen and Grover](https://arxiv.org/html/2610.11235v1) · [Fixed-core half-plane geometry](../half_plane_otoc/report.md)

The direct scan contains 939 finite-width CMI values and 819 adjacent-width differences. It uses the occupied-band projector on two parent grids and checks inversion-related eigensolvers. The independent bulk computation compares direct fiber entropies, entropies from interval-to-exterior covariance singular values, and separated-exterior mutual information. The deep-tail method checks exterior size, quadrature and the arithmetic floor separately. The boundary-excess analysis also checks changes across the three largest available widths at each geometry. [Finite rectangles](finite.md) · [Bulk algorithms and numerical checks](bulk.md) · [Boundary-excess algorithm](excess.md)

To regenerate the figure and summary tables from the archived numerical inputs, run the following from the repository root. Each method note gives the commands for rebuilding its input tables.

~~~sh
python3 followup/width_first_cmi/lower_bound.py
python3 followup/width_first_cmi/analyze.py
python3 -m pytest -q
~~~

The tests include an exact finite-cylinder comparison between a real-space calculation retaining every transverse row and the independently normalized transverse-momentum average. [Cylinder regression](../../tests/test_width_first_cmi.py)

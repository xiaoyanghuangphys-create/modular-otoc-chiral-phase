# Fast modular propagation at a single chiral boundary

**Half-plane numerics for the connected quarter-regulated OTOC and boundary conditional mutual information**

## Findings

A two-cell strip underestimates how far a weak modular signal can travel. At the regular mass $m=-1.5$, the fastest measured two-cell band moves at 2.25148 sites per unit modular time. In the **half-plane**, the signed connected OTOC at velocity $v=-5$ and time $s=1024$ is $-2.909\times10^{-21}$. Two single-boundary calculations agree on its magnitude and sign. Summing the real stationary points of the measured bands gives $-2.910\times10^{-21}$. The leading quarter kernels receive contributions from higher entanglement bands with small but nonzero weight on the boundary orbital.

The exceptional masses $m=-1$ and $m=-0.5$ produce much larger signals at substantially higher speeds, in both directions. At $s=512$, $v=+16$ and separation 8192, their signed OTOCs are $+3.61\times10^{-11}$ and $+3.22\times10^{-9}$. The time-zero backgrounds at the same sites are orders of magnitude smaller. In a narrow tube about this ray, a power law close to $1/s$ predicts the held-out amplitudes much better than a pure exponential.

The entropic comparison remains correspondingly sharp over the measured buffers. For the regular mass at graph radius 36, a positive variational calculation gives a sampled bracket of about $[0.83,1.48]\times10^{-19}$ nats. At radius 40, the exceptional masses still give $7.37\times10^{-11}$ and $1.66\times10^{-8}$ nats. A finite half-plane Markov length at the regular mass, and the ultimate exponential-cone speeds of all three half-planes, remain open.

## Geometry and observable

We fill the lower band of the isotropic Qi–Wu–Zhang model and retain $R=\{x\ge0\}\times\mathbb Z$. Each unit cell has two orbitals. All three parents have Chern number $+1$ in the repository convention. The bulk gaps in mass order $-1.5,-1,-0.5$ are 1, 2 and 1. We study the marginal of the infinite periodic parent with a single entanglement cut. The local parity source $O=1-2c^\dagger_u c_u$ occupies orbital 1 of the boundary cell at the origin. Its target $B$ is translated by signed integer $y$ along the same edge. With $C=P_{RR}$, the modular phase and Fourier sign are $e^{is\log[(1-C)/C]}$ and $e^{iky}$. The signed ray is therefore $v=y/s=-\varepsilon'(k)$.

In finite volume put $\rho=\rho_R$, $X_s=\rho^{-is}O\rho^{is}$ and $Q(A)=\operatorname{Tr}[(\rho^{1/4}A\rho^{1/4})^2]$. The measured connected contour is
$$
 G(s,y)=\operatorname{Tr}[(\rho^{1/4}X_s\rho^{1/4}B)^2]-Q(O)Q(B).
$$
The half-plane calculation defines this local quantity by its Gaussian boundary spectral measure. The two mixed kernels carry weights $2p^{1/4}(1-p)^{3/4}$ and $2p^{3/4}(1-p)^{1/4}$. The connected polynomial is evaluated directly from their complex values, which avoids subtracting two order-one traces. We also compute $\Delta F=G(s,y)-G(0,y)$ and, by a separate solver, the ordinary propagator. A finite-time signed point, an RMS in $|y-vs|\le\lfloor\sqrt{s}\rfloor$ (minimum radius three in the map grids), and the asymptotic pointwise rate $\limsup_{s\to\infty}s^{-1}\log|G(s,\lfloor vs\rfloor)|$ answer different questions.

## Direct calculations on one boundary

1. **Fold the cross-cut projector.** Reflection and orbital exchange turn the cross-cut block into a Hermitian Hankel operator $D$ with $D^2=C(1-C)$ and $[D,C]=0$. Its entries decay with distance from the physical cut. We approximate this compact operator by normal sections up to 40 cells and recover both possible occupations for each singular value from a second boundary moment. This gives the quarter-weighted functions of the **half-line** covariance. Increasing the section size introduces no second entanglement cut. The geometry and a uniform normal truncation bound are derived in the method notes. [One-cut Hankel calculation](hankel.md)
2. **Solve a commuting half-line operator.** The linearly position-weighted lattice Hamiltonian (boost) commutes with the bulk band projector and decouples exactly across the cut. An independent Fourier calculation obtains the boundary particle and hole overlaps of its modes. We use their positive norms and explicitly track the small overlap. Multiprecision transverse coefficients and a separate real-saddle reconstruction resolve very weak regular-model signals. The construction is related to commuting-operator approaches for entanglement Hamiltonians of free hopping chains. [Boost calculation](direct.md) · [Eisler, Di Giulio, Tonni and Peschel](https://arxiv.org/abs/2007.01804)
3. **Approach the boundary by finite strips.** Positive occupied and empty factors give independent comparisons for widths 4 through 48. There are 66 primary finite grids and 6,126 signed rows, plus a dedicated regular-model late-time scan. A finite section of the Hankel operator and a finite strip of the covariance have different truncation errors. [Width convergence](width.md) · [Two-cell velocity reference](data/two_cell_speeds.csv)
4. **Bracket the entire-exterior CMI.** For the same boundary cell $A$, $B_\ell$ is its intrinsic graph neighborhood with $A$ removed and $C_\ell$ is the whole remaining half-plane. Upper and lower boundary resolvents bracket the required entropy increment. Two positive calculations extend the regular-model data below the scale at which entropy subtraction becomes unreliable. [CMI calculation](cmi.md)

## The regular mass has a late directed tail

| $v$ | $s$ | Signed half-plane $G$ | Boost numerical allowance | Leading signed saddle result |
|---:|---:|---:|---:|---:|
| $-4$ | 1024 | $-1.06046\times10^{-16}$ | $6.36\times10^{-21}$ | $-1.06499\times10^{-16}$ |
| $-5$ | 1024 | $-2.90868\times10^{-21}$ | $1.88\times10^{-23}$ | $-2.91034\times10^{-21}$ |
| $-6$ | 1024 | unresolved | $4.59\times10^{-26}$ | $-1.89\times10^{-27}$ |
| $+3,+4,+5,+6$ | 1024 | unresolved | about $5\times10^{-27}$ per ray | below measurement resolution |

The independent Hankel values at $v=-4,-5$ are $-1.06046\times10^{-16}$ and $-2.90768\times10^{-21}$. At $v=-5$ the boost tube RMS at $s=256,512,768,1024$ is $5.54,3.09,1.88,1.46$ in units of $10^{-21}$. Multiplying by $s$ gives $1.42,1.58,1.44,1.49$ in units of $10^{-18}$. This agrees with a late $1/s$ envelope on the sampled ray. The signed saddle reconstruction also resolves oscillations that a fit to a positive envelope cannot test. These results provide numerical evidence for a dynamical algebraic contribution at this velocity.

At $v=-4$, an exponential with a power prefactor describes the finite-strip tube well over the earlier window through time 640. By time 1024 a different, much smaller stationary contribution is visible. Two of the largest $v=-5$ contributions to the first quarter kernel are on boost label $j=4$, with stationary momenta near 0.253 and 0.688. The other quarter kernel has reflected partners on $j=-5$. The largest sampled absolute left-going speeds on labels $j=4,6,8,10$ are 5.55, 7.23, 8.92, 10.61. The orbital weights at the last two maxima are $1.77\times10^{-12}$ and $6.85\times10^{-16}$. The higher velocities come with rapidly decreasing visibility. Observation of a fast entanglement band alone does not settle the rate of the connected observable. [Signed late-time checks](data/direct_regular_late.csv) · [Resolved saddles and overlap weights](data/direct_regular_saddles_L1.csv)

![Regular half-plane boost velocities, boundary weights and measured saddle reconstruction](figures/direct_regular_boost.png)

## Exceptional contacts retain stronger tails on both sides

The table uses time 512 and $|y|=8192$. The central estimate uses a nonuniform quadrature clustered at the contacts. The allowances combine changes in the two complex kernels, independent Fourier evaluation where available, and propagation through the connected polynomial. They are empirical precision checks.

| $m$ | $v$ | Signed $G$ | Approximate allowance | Magnitude of same-site static estimate |
|---:|---:|---:|---:|---:|
| $-1$ | $-16$ | $+6.64\times10^{-10}$ | $7.3\times10^{-12}$ | below $10^{-21}$ |
| $-1$ | $+16$ | $+3.61\times10^{-11}$ | $1.9\times10^{-12}$ | below $10^{-21}$ |
| $-0.5$ | $-16$ | $-3.30\times10^{-9}$ | $2.0\times10^{-10}$ | about $3.5\times10^{-20}$ |
| $-0.5$ | $+16$ | $+3.22\times10^{-9}$ | $2.9\times10^{-10}$ | about $3.5\times10^{-20}$ |

For $v=+16$, the power exponents trained on the resolved expanding-tube sequence starting at $s=64$ are 1.006 and 1.003 for $m=-1,-0.5$. On held-out times through 768, their RMS log errors are 0.015 and 0.016, versus 1.16 and 1.14 for a pure exponential. The negative ray gives exponents 1.039 and 1.026. At $v=+32$, $s=32$, width 32 already gives $-7.59\times10^{-11}$ and $+2.38\times10^{-9}$ at the two exceptional masses. Several late pointwise measurements at extremely high velocity are censored because the signed answer lies near an interference zero or changes appreciably with the tangential mesh. The archive retains the signs, static values, masks and tube statistics. [Matched cross-checks](data/ray_checks.csv) · [Fit windows and held-out errors](data/ray_fits.csv) · [Independent boost masks](data/direct_comparison.csv)

A separate multiprecision Fourier expansion of the half-line Hankel operator probes the exceptional momenta without replacing small occupations by zero. At distance $q=10^{-4}$ from $k=0$ for $m=-1$, the first near-empty and near-full modes have small probabilities $2.441\times10^{-36}$ and $2.442\times10^{-36}$, with weights near $1/4$ each. Across successive decades their probabilities scale approximately as $q^8$. At the positive $m=-0.5$ contact the probabilities are $4.889\times10^{-21}$ and $1.122\times10^{-19}$ with boundary weights 0.0863 and 0.4137, and scale approximately as $q^4$. Higher pairs have steeper powers and smaller local weights. The logarithmic modular energy diverges near the contacts while each quarter weight attenuates the corresponding signal. At $m=-0.5$ the resolved static signal itself falls from $5.62\times10^{-13}$ at $y=128$ to $2.26\times10^{-15}$ at 512, consistent over that window with an inverse fourth power. Measuring the time dependence and both quarter kernels separates this static tail from the much larger moving signal. [Contact spectra and charge consistency](data/contact_modes.csv)

![Resolved regular and exceptional ray envelopes, static background and contact probabilities](figures/half_plane_rays.png)

## Conditional mutual information in the same geometry

| Buffer radius $\ell$ | $m=-1.5$ | $m=-1$ | $m=-0.5$ |
|---:|---:|---:|---:|
| 8 | $3.35\times10^{-6}$ | $4.81\times10^{-6}$ | $1.41\times10^{-4}$ |
| 20 | $3.68\times10^{-12}$ | $9.56\times10^{-9}$ | $3.02\times10^{-7}$ |
| 36 | $[0.83,1.48]\times10^{-19}$ | not sampled | not sampled |
| 40 | unresolved | $7.37\times10^{-11}$ | $1.66\times10^{-8}$ |

The $m=-1.5$ values at radii 20 and 36 use the refined positive calculation. At radius 30 the corresponding bracket is $[5.91,6.04]\times10^{-17}$. The width-correction estimate on the matching coarse finite parent at width 40 is $1.72\times10^{-26}$, with an additional $1.12\times10^{-25}$ bound from the omitted small-resolvent interval. The bracketing inequalities hold in exact arithmetic. The numbers still depend on numerical integration and on approximating the infinite parent. They support rapid CMI decay at the regular mass over the accessible range. The existing proof rules out finite Markov length in the two exceptional half-planes. It leaves the regular half-plane open. [Entire-exterior profiles](data/cmi_summary.csv) · [Positive regular calculation](data/cmi/completion_fine_order8.csv) · [Earlier Markov-length proof](../noiseless_boundary_markov/report.md)

![Entire-exterior half-plane CMI and its width sensitivity](figures/cmi_halfline.png)

## What the numerics settle

The regular half-plane has resolved directed propagation beyond both the dominant ridge and the fastest measured width-two band. The negative-velocity data at $v=-5$ agree with the full signed stationary-phase prediction, while the positive counterpart is below resolution. Both exceptional models retain much stronger time-dependent signals on fast rays in both directions. These findings distinguish three features that need separate measurements. These are edge chirality, the visibility of higher entanglement bands, and the asymptotic suppression of the exact connected contour.

Establishing an infinite cone on a half-plane would require control of all relevant bands and interference on arbitrarily fast rays, with the infinite geometry taken before the long-time limit. A finite cone would require an upper bound on the complete exterior family of rays. Neither follows from a finite scan or from unresolved positive-side measurements. Likewise, the observed decay of the regular CMI over 36 layers does not establish an exponential envelope for all buffers. The data and code below preserve these open distinctions. [Algorithms, reproduction and raw outputs](README.md)

# Regulated dynamics on a cylinder

The calculations in this section use the fixed-source convention. The initial parity sits at normal coordinate $j$ and tangential coordinate 0, and the static target parity sits at $(j,y)$. Layer 0 is the left boundary of $0\le j<W$ and layer $W-1$ is the right boundary. Positive $y$ is the positive parent Fourier coordinate. A state mode has wavefunction $e^{ik_y y}$ and the Heisenberg-evolved probe vector has phase $e^{+ish}$. Its stationary phase is therefore $y/s=-\partial_{k_y} h$. For the convention with the operator at $y$ evolved, translate both insertions by $-y$ and read the fixed-source map at $-y$. The data files store all signed separations, with this reflection giving the second convention exactly. Directly evolving the probe initially at $y$ in 210 independent checks reproduces the reflected FFT contour within $9.16\times10^{-16}$. Every probe acts on one complete physical site, including the parities of its rotated single orbitals.

## Computing the fractional-power contour

For a Gaussian number-conserving state the single-particle covariance has eigenvalues $e$ and modular energies $h=\log(1-e)-\log e$. Exterior-algebra second quantization preserves products, and summing the traces on all exterior powers gives $\operatorname{Tr}\Gamma(M)=\det(I+M)$. Thus a rank-$r$ parity is $\Gamma(I-2uu^\dagger)$ for an isometry $u$. Evolve its columns by $e^{ish}$. In a faithful state the four insertions give $\det(I-C)\det[I+\prod_{j=1}^4 e^{-h/4}V_j]$ in contour order. For two insertions replace 4 by 2. Direct formation of $e^{-h/4}$ can amplify roundoff.

Use $q=2,4$, $L=(1-C)^{1/q}$ and $M=C^{1/q}$. Form a $q$-block cyclic matrix with diagonal $L$, superdiagonal $-MV_j$ and lower-left $+MV_q$. Factoring out the diagonal $L$ and eliminating the first $q-1$ blocks gives $\det(L)^q\det[I+\prod_j(L^{-1}MV_j)]$, up to a cyclic permutation. The bounded block polynomial extends to singular covariances by continuity for fixed reflections. Let $S$ denote the forward block shift with a minus sign on wrap, so $S^q=-I$. For identity reflections the matrix is $H_0=L-MS$, with determinant 1 and inverse $\sum_{k=0}^{q-1} L^{q-1-k}M^k S^k$. In the determinant lemma, the update for edge $j$ is $2\sigma_j M u_j u_j^\dagger$ in block $(j,j+1\bmod q)$, where $\sigma_j$ is negative on wrap. In zero-based indexing set $p=(i+1)\bmod q$ and $k=(j-p)\bmod q$. The reduced determinant has blocks

$$
D_{ij}=\delta_{ij}I+2\sigma_j(-1)^{\lfloor(p+k)/q\rfloor}
 u_i^\dagger (1-C)^{(q-1-k)/q}C^{(k+1)/q}u_j .
$$

For each $s$, first cache the Fourier-mode diagonal weights and take inner products of weighted probe columns. Then FFT the $k_y$ overlaps between a moving and stationary insertion for all separations at once. Finally use complex sign/log-determinants on $qr$ dimensions for each separation. With $n_k=2W$, cylinder diagonalization costs $O(L_y n_k^3)$ once, and the principal map costs per time for fixed $q,r$ scale as $O(L_y n_k+L_y\log L_y)$ plus $L_y$ small determinants. We store the real part after recording the imaginary residual. The worst residual in 88 maps was $5.93\times10^{-17}$. The largest $|F|$ was $1+9\times10^{-16}$.

For the local error restrict the *covariance* to the graph ball $AB_\ell$. Diagonalize, evolve the original probe with its marginal generator, embed the resulting columns into $R$, and transform them to the global covariance basis. Evaluate the two-factor determinant for full–full, local–local and full–local pairs. Their combination $Q_{ff}+Q_{ll}-2\operatorname{Re}Q_{fl}$ is $E^2$. Use the same global contour weights to evaluate both four-point functions. We retain the signed raw $E^2$ in the machine table. The smallest value was $-4.44\times10^{-16}$, so errors around $10^{-8}$ can be cancellation dominated. The CMI in this calculation uses the entire remaining cylinder and $d_A=4$.

## Direction, controls and probe dependence

![Fixed-source regulated contour maps](../figures/dynamics_contours.png)

**Figure D1.** Columns show raw $F$, disconnected $F_d$, signed $G$, absolute $G$ and $F(s)-F(0)$. Every row uses the same column color scales. Normal coordinate 0, orbital 1, $L_x=32$, $W=10$, $L_y=256$. The plotted window includes both signs of time and $|y|\le30$. At $s=0$, $F$ can differ from $F_d$ at disjoint short separations. For $m=-1$ the maximum static disjoint $|G|$ is about 0.00465, compared with a moving peak of 0.05111 at $s=4$.

| Model | $F_d$ | Largest $\lvert G\rvert$ on $-y$, $s=4$ | Largest $\lvert G\rvert$ on $+y$, $s=4$ |
|---|---:|---:|---:|
| $m=-1$ | 0.123991 | 0.0511062 at −5 | 0.00000166 at +1 |
| $m=-1$, $k_y$ reflected | 0.123991 | 0.00000166 at −1 | 0.0511062 at +5 |
| $m=+1$ | 0.123991 | 0.00000166 at −1 | 0.0511062 at +5 |
| $m=-1$, $a_x=0.7$ | 0.125418 | 0.0239135 at −5 | 0.0004353 at +5 |
| $m=+3$ | 0.814276 | 0.0069676 at −4 | 0.0227502 at +2 |
| Atomic | 1 | 0 | 0 |

The reflected model, opposite-Chern mass and opposite cut at $m=-1$ reproduce the reflected reference map to absolute deviations at most $4.15\times10^{-7}$ over the primary grid. The trivial model has a visible asymmetric bidirectional signal. A directional imbalance alone therefore does not identify the Chern phase. Reducing $a_x$ leaves the Chern number fixed while halving the dominant peak at $s=4$.

![Local probes and changing normal coordinate](../figures/dynamics_probes.png)

**Figure D2.** Each panel uses identical source and target probes and the same signed color scale. For $m=-1$ at $s=4$, the peak disjoint $|G|$ is 0.05111 for orbital 1. It is 0.005221 for both-orbital parity, 0.01106 for parity of $(1,1)/\sqrt2$, 0.09683 for $(1,i)/\sqrt2$ and 0.00009758 for $(1,-i)/\sqrt2$. Orthogonal local orbitals can therefore differ by nearly three orders of magnitude. Moving orbital 1 to layers 1 and 4 reduces the peak to $5.72\times10^{-5}$ and approximately $1.4\times10^{-8}$. The latter is below the measured interior cutoff sensitivity, and its detailed structure is unresolved. Normalizing by a tiny baseline would obscure the contrast in absolute amplitude.

![Cylinder entanglement spectrum and edge polarization](../figures/dynamics_spectrum.png)

**Figure D3.** One-particle modular energies versus $k_y$, colored by the imbalance of probability on the two outermost layers. At exactly degenerate momenta the eigenvectors can mix the boundaries. Adjacent momenta resolve the localization. Where the left-localized branch crosses zero its sampled derivative is approximately $+2.000$ for $m=-1$, $-2.000$ for the reflected model and $m=+1$, and $+2.41$ for $a_x=0.7$. The trivial model has no such crossing. A fixed-source ridge involves weighted combinations of propagation amplitudes from a range of momenta. Its slope need not equal the slope at the zero crossing.

## Fixed absolute thresholds and a dispersing packet

At each sign of $y$ we extract the largest integer $1\le r\le L_y/4$ whose absolute connected OTOC reaches 0.005, 0.01, 0.02 or 0.04. We also extract crossings of the absolute temporal change. A missing crossing is blank. Magnitudes below $10^{-12}$ have no reported ridge. The table of local window slopes requires all sampled times in a window to cross. It also records coverage and whether the threshold exceeds the measured equal-time spatial background. These window slopes characterize finite data only.

![Late-time peaks and absolute thresholds](../figures/dynamics_fronts.png)

**Figure D4.** $m=-1$, orbital 1, $W=10$, fixed source at the left boundary. The curves of farthest crossings end when the threshold is no longer attained. The right panel shows shrinking peak heights despite the approximately linear growth of distance. The middle panel omits points for which $1.15s\ge L_y/4$ to reduce wraparound contamination near the peak. Comparison of $L_y=4096$ with 8192 tests residual finite-circumference effects.

| $s$ | Location of peak, $L_y=8192$ | Peak $\lvert G\rvert$, $L_y=8192$ | Peak $\lvert G\rvert$, $L_y=4096$ |
|---:|---:|---:|---:|
| 64 | −69 | 0.013696 | 0.013696 |
| 128 | −135 | 0.010771 | 0.010770 |
| 256 | −269 | 0.006821 | 0.006812 |
| 512 | −536 | 0.004275 | 0.004245 |
| 768 | −801 | 0.003245 | unrun |

On $L_y=4096$, linear slopes of ridge distance against $s$ in the windows $[8,32]$, $[32,128]$ and $[64,512]$ are 1.067, 1.052 and 1.041 respectively. For the first two windows the 0.005 crossing gives 1.018 and 1.039, and the 0.01 crossing gives 1.040 and 1.035. The 0.02 crossing is present at only one of the 25 sampled times in $[32,128]$. By $s=512$ even 0.005 exceeds the maximum over all $y$, including the opposite side of the cylinder. The pure-state cutoff-phase guard derived in the purification section keeps this upper bound below 0.005. At $(W,L_y)=(16,4096)$ the peak at $s=512$ is 0.004245. By contrast $L_y=1024$ at that time places the peak on the wrong side through periodic wrapping. The packet carries a reproducible direction and ridge slope. These observations do not determine an infinite-volume, infinite-time fixed-threshold butterfly velocity. We measured no Lyapunov exponent.

## Marginal flow and direct CMI bound

![Truncation versus measured-CMI and OTOC bounds](../figures/dynamics_truncation.png)

**Figure D5.** Graph balls about a single left-cut site on $(L_x,W,L_y)=(24,6,32)$. Dashed lines evaluate Theorem 3 using its actual measured CMI, while the solid lines give weighted truncation errors. The right panel tests the four-point Lipschitz bound at one fixed target. Larger times frequently meet the trivial upper cap of 2.

For $s=0.25$ the reference $m=-1$ has $(\eta,E,E_{\rm bound})=(0.021834,0.029910,1.35683)$ at $\ell=2$, $(0.00106434,0.00904784,0.678857)$ at $\ell=4$, and approximately $(4\times10^{-6},0.002238,0.181667)$ at $\ell=8$. Over the reference pure grid the largest $E/E_{\rm bound}$ is 0.236 and the largest $|F-F_{\rm loc}|/(2E)$ is 0.097 for resolved $E>10^{-6}$. Across all 11,520 rows including noise, directions, distances and cutoffs, the two maxima are 0.564 and 0.241 as upper roundings. Restricting the theorem bound to its uncapped branch gives a maximal $E/E_{\rm bound}$ of 0.060. All observed values satisfy the stated inequalities to the measured precision.

## Precision and checks

The default time generator uses $h=\log\max(1-e,10^{-11})-\log\max(e,10^{-11})$. Contour probabilities are clipped only to the physical interval $[0,1]$. This implements finite phases at deterministic modes and caps phases at nearby modes whose true logarithm is ill conditioned. On the reference cylinder 1850 of 5120 modes are within $10^{-14}$ of an endpoint. The smallest observed resolved particle/hole probability above this threshold is $1.0103\times10^{-14}$. Fock-space tests separately impose exact deterministic occupancies and vary their extension phases. Local and full weighted observables sandwich the supported blocks. For ordinary uniform approximation one can choose $K=-\log\rho$ on its support and zero on its many-body kernel.

Sweeps at cutoffs $10^{-8},10^{-11},10^{-14}$ give maximum absolute deviations of $1.23\times10^{-4}$ and $1.09\times10^{-5}$ relative to the middle cutoff for the $m=-1$ outer-layer orbital-1 map on the sampled $|s|\le12$ grid. The analogous inner-layer deviations are $1.43\times10^{-7}$ and $5.86\times10^{-8}$. For the sparse $L_y=4096$ long-time grid, outer-layer differences are $4.47\times10^{-6}$ and $4.13\times10^{-7}$. For $E$ in the baseline and trivial truncation runs the largest respective shifts are $2.97\times10^{-4}$ and $1.01\times10^{-7}$. These checks motivate absolute thresholds with measurable margins; features smaller than their systematic error cannot be interpreted as resolved fronts.

Four automated dynamics tests cover independent many-body traces, covariance restrictions of a pure Slater determinant, noncommuting rotated rank-one and rank-two parities, signed times, entropy, $Q$ invariance, direct Schatten error, the full-buffer limit and deterministic extension phases. Generic Fock versus contour discrepancies are at most $1.23\times10^{-15}$. The FFT versus direct-mode and real-space checks differ by at most $2.78\times10^{-16}$. An analytic diagonal Fock reference with particle/hole probabilities as small as $10^{-14}$ gives residual $4.17\times10^{-16}$ at cutoff $10^{-14}$ and a cutoff-induced deviation up to $1.38\times10^{-4}$.

## Gaussian noise

![Noise grid with absolute amplitudes](../figures/dynamics_noise.png)

**Figure D6.** Same orientation and fixed source as Figure D1 for $m=-1$ after independent mode mixing with maximally mixed ancillas. The model holds $C_p=(1-p)C_0+pI/2$, including on every restricted region. At $p=1$ the generator vanishes and disjoint connected OTOCs are zero.

At $s=4$ the largest $-y$ disjoint signals for $p=0,0.01,0.05,0.15,0.3,0.6,1$ are 0.05111, 0.07439, 0.08767, 0.18767, 0.35716, 0.40263 and 0, respectively. The maximizing site moves from −5 through −4 and −2 to −1 by $p=0.15$. A larger peak at the adjacent site is compatible with slower tangential propagation. The disconnected baseline changes from 0.12399 to 0.83145 by $p=0.6$. At $s=0.25,\ell=4$, the truncation error at the same seven noise levels is 0.009048, 0.006180, 0.006658, 0.006804, 0.006129, 0.003791 and 0. Finite noise neither preserves peak amplitudes nor makes their noise dependence a topological coefficient.

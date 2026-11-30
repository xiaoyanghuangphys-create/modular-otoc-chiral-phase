# Modular dynamics at a Chern-insulator entanglement cut

A chiral entanglement spectrum can give a strongly directional modular signal and a finite-instance obstruction to shallow circuits. The same data leave the exponential Markov-length hypothesis for the noiseless reduced boundary state unresolved.

1. **The oriented disk resolves chirality.** On a $48\times48$ periodic parent with disk radius 12, $J=+1.047197315$ at $m=-1$ and $-1.047197315$ after reflecting $k_y$. Both agree with $\pi C/3$ within $2.4\times10^{-7}$ for the independently measured Chern numbers $C=+1,-1$. The trivial $m=3$ result is $-2.12\times10^{-8}$. Onsite Gaussian mixing at $p=0.05$ reduces the radius-eight value from 1.047186 to 0.683046.
2. **Boundary CMI has a slow, resolved tail.** For the one-site core at $m=-1$, the CMI to the *entire remaining cylinder* is $9.56\times10^{-9}$ at buffer 20 and $7.36\times10^{-11}$ at buffer 40 on the $W=44,L_y=144$ strip. The local decay length reaches 5.16 sites on the last interval. Fitting buffers 2–8 on a smaller strip gave 0.701 sites. MI admits a size-uniform exponential bound, including for the noiseless edge. The same proof gives a parent and fully buffered interior CMI bound. A separate argument gives exponential boundary CMI for every fixed $p>0$.
3. **A directional wave packet loses absolute amplitude.** At the lower cut of the $m=-1$ model, the largest disjoint orbital-1 signal at $s=4$ is 0.05111 at $y=-5$ and only $1.66\times10^{-6}$ anywhere in the positive direction. Reflection reverses the pattern. The trivial model also has unequal directional maxima, 0.02275 and 0.00697. On a circumference of 8192 the peak moves to $y=-536$ at $s=512$ while its amplitude falls to 0.004275. A fixed threshold of 0.005 has no crossing there. The measured ridge speed is about 1.04 sites per modular time.
4. **The measured CMI bounds local flow, with considerable slack.** At $s=0.25$, $\ell=4$, the actual marginal gives $E=0.00905$ against a bound of 0.67886. At $\ell=8$ the values are 0.00224 and 0.18167. A finite-grid exponential envelope anchored at $2\log4$ gives a nominal slope 10.38 for $m=-1$. Neither a size-uniform pure-edge Markov length nor an asymptotic fixed-threshold velocity is identified by these numbers.
5. **The regulated signal yields a finite-depth obstruction.** For $m=-1$, $W=10,L_y=4096,s=128$, the separation-135 signal is 0.01076993. A Gaussian purification bounds the static contribution of *any* even exterior contraction at gap eight by 0.00055560. Allowing 0.00051726 for cutoff phases and numerical error, a nearest-neighbor circuit achieving ordinary operator-norm error 0.001 requires **at least 128 layers**. The general entropy-only correction saturates at its trivial value 2 on the scanned grids. This finite-instance computation uses floating-point error checks and makes no oracle-query or infinite-time hardness claim.

The next analytical question is the large-buffer asymptotic of the noiseless half-plane conditional entropy increment. The local spectral-measure formula below isolates the near-deterministic eigenmodes that defeat a short-window fit. A derivation using its small-resolvent-parameter behavior could distinguish a power tail from a long exponential crossover.

## Model, geometry and measured quantities

We fill the lower band of the two-orbital Qi–Wu–Zhang Hamiltonian
$$
 H(k)=a_x\sin k_x\,\sigma_x+\tau\sin k_y\,\sigma_y+
             (m+\cos k_x+\cos k_y)\sigma_z .
$$
The baseline has $a_x=1,\tau=1$. The reflection has $\tau=-1$ and the deformation has $a_x=0.7$. The atomic control fills the negative eigenstate of $\sigma_z$ at every site. A site has Fock dimension four. The parent is periodic along both axes, at half filling. System size $L_x\times L_y$, lattice spacing one, and natural logarithms apply throughout. For Bloch field $d$, $P_-(k)=(I-\hat d\cdot\sigma)/2$. In our convention $C_{ij}=\langle c_j^\dagger c_i\rangle$, its inverse Fourier transform is the real-space kernel. Selecting sites on both indices gives the actual Gaussian marginal. The minimum band separation is $2\min_k |d(k)|$ on the indicated grid. The primary even grids include the gap minima for the masses studied and the within-phase deformation. A normalized occupied eigenvector at each mesh point supplies the unit-modulus overlaps used in the plaquette Chern calculation.

The entanglement cut is made by keeping $0\le x<W$ and every periodic $y$, with a nonempty traced strip. We distinguish the full parent, the near and far sides of the retained strip, and a separate three-sector disk. We use $j$ for a layer normal to the cut and $y$ for signed tangential separation (the variable called $x$ in the OTOC definition in the brief). “Left cut” and “lower cut” both refer to $j=0$. A parent ground state has trivial modular action on its one-dimensional support, so all dynamical measurements use a reduced state.

The modular conventions are $K=-\log\rho$, $U(s)=e^{-isK}=\rho^{is}$, and $X(s)=U^\dagger X U$. For disjoint $A,B,C$ covering the simulation region we use
$$
\eta=S(AB)+S(BC)-S(B)-S(ABC),\qquad M=S(A)+S(C)-S(AC).
$$
For the primary dynamics, evolve the source $O_0$ and use the same local parity $B_y$ translated along the cut. A single-orbital parity is $1-2n$; the two-orbital onsite parity is their product. Rotations of the local single-particle basis preserve Hermiticity, unit norm and even fermion parity. For $X=O_0(s)$ define
$$
 F=\mathrm{Tr}(\rho^{1/4}X\rho^{1/4}B_y\rho^{1/4}X\rho^{1/4}B_y),\quad
 Q(X)=\mathrm{Tr}(\rho^{1/2}X\rho^{1/2}X),\quad
 \mathcal G=F-Q(X)Q(B_y).
$$
We use $G$ as shorthand for this fixed-source connected contour where the convention is labeled. Translation sends the alternative moving-probe convention to the same map at $-y$. The stationary two-point product is $F_d=Q(O_0)Q(B_y)$. Tables and plots retain $F-F(0,y)$ as a separate test of time dependence. The reduced-state logarithm and the logarithm of an actual smaller marginal generate different unitaries; the measured truncation error is the Hilbert–Schmidt norm of their difference on the probe, sandwiched between global $\rho^{1/4}$ factors. All projected generator constants cancel out of conjugation.

The work addresses free, number-conserving Gaussian states and the ordinary geometric circuit cost for a specified finite Fock-space target. The baseline model, both chiralities, an explicit reflection, a trivial insulator, an atomic control, a gap-preserving hopping change, six further masses and seven noise strengths are represented in the data. The long-time and largest-width scans concentrate on $m=-1$. The full parameter index records the different coverage of each setting.

### Computational recipes

The following pseudocode specifies the four primary measurements. Here `restrict` selects the orbitals of every listed site, `entropy` sums binary entropies, and `contour(q, ...)` evaluates the bounded low-rank determinant on the specified global covariance.

```text
Buffered information
  Select A, its intradomain neighborhood AB, and C = R minus AB.
  Read entropies of AB, BC, B, R for CMI and of A, C, AC for MI.
  For one-site deep tails, difference the conditional entropy increments
  using the two resolvents on A, then check by eigenvalue interlacing.

Fixed-source contour
  Diagonalize the x-strip covariance for each tangential momentum.
  Express the source orbital columns u in that eigenbasis.
  Multiply by exp(+i s h), Fourier translate the fixed target v.
  F = contour(4, u(s), v, u(s), v).  Subtract Q(u) Q(v) to get G.

Marginal flow
  Diagonalize restrict(C_R, AB), apply its modular phase to u on AB.
  Embed those columns by zero into R and evaluate all contours with C_R.
  E squared = Q(full) + Q(local) - 2 Re contour(2, full, local).

Disk response
  Diagonalize restrict(C_D, AB) and restrict(C_D, BC) separately.
  Embed both spectral logarithms in D and contract i tr C_D [h_AB,h_BC].
  Evolve C_D by the embedded AB unitary; difference S(BC) at +/-ds.
```

## Disk chirality and its entropy response

The parent has a positive direct gap and no physical edge. We use the Berry connection $i\langle u|\partial_k u\rangle$, positively oriented $(k_x,k_y)$ plaquettes, and the negative phase of the loop of forward occupied-band overlaps. For the real-space disk, $x$ points right and $y$ up. Label the three sectors $A,B,C$ clockwise. For a reproducible dividing ray, subtract 0.163 radians from each polar angle, reduce modulo $2\pi$, and assign the successive counterclockwise thirds to $C,B,A$. The main circle is centered at $(L/2+1/2,L/2+1/2)$. These choices fix both independently measured signs. Exchanging $A$ and $C$ reverses the commutator.

![The disk uses adjacent sectors with the exterior traced out. On the strip, blue-green is the one-site core, orange its graph buffer of width three, and violet the entire remaining cylinder. Gray sites are traced out. The strip panel shows a local window along the periodic tangent.](../figures/chirality_geometries.png)

For gauge-invariant Gaussian states, diagonalize each restricted one-particle covariance $C_X$, with eigenvalues $\nu$. The Fock density factors into independent Bernoulli occupations. Thus $S(X)=\sum h_2(\nu)$ in nats, $h_X$ has eigenvalues $\log(1-\nu)-\log\nu$, and $K_X=d\Gamma(h_X)+\mathrm{constant}$. Embedding $h_X$ by zero outside $X$, the Lie algebra identity $[d\Gamma(h_1),d\Gamma(h_2)]=d\Gamma([h_1,h_2])$ gives
$$
J=i\,\mathrm{tr}\,C_D[h_{AB},h_{BC}]
  =-2\,\mathrm{Im}\,\mathrm{tr}(C_Dh_{AB}h_{BC}).
$$
Algorithmically, select the disk covariance from the inverse Fourier transform, diagonalize its two overlapping principal submatrices, embed their spectral logarithms, and contract the trace. With $n$ disk orbitals the work is cubic and memory quadratic. Only the generator logarithm is capped. For the independent entropy-response test, conjugate $C_D$ by the embedded $e^{-ish_{AB}}$, restrict the result to $BC$, and difference its entropies at $\pm\Delta s$. For faithful marginals, differentiating $S(BC)$ gives $\mathrm{Tr}\,K_{BC}(-i[K_{AB},\rho_D])=J$. For a two-sided differentiable positive marginal arising from a finite Hamiltonian, its zero eigenvalues acquire at most order $s^2$ weight, which contributes zero first derivative to $-t\log t$. This explains use of the support derivative at a fixed finite extension. Cutoff convergence and time-step convergence are separate checks.

| Parent model | Chern | Direct gap | $J$ at radius 12 |
|---|---:|---:|---:|
| $m=-1$ | +1 | 2 | 1.0471973150 |
| $m=+1$ | −1 | 2 | −1.0471973150 |
| $m=-1$, reflected $k_y$ | −1 | 2 | −1.0471973150 |
| $m=-1$, $0.7\sin k_x$ | +1 | 1.4 | 1.0471962819 |
| $m=+3$ | 0 | 2 | −0.0000000212 |
| Atomic projector | 0 | 2 | 0 |

On a $48\times48$ torus the $m=-1$ discrepancy from $\pi/3$ falls from 0.08728 at radius two to $2.36\times10^{-7}$ at radius 12. At fixed radius eight the results are 1.0471855873, 1.0471859024 and 1.0471859010 for $L=24,32,48$. At $L=48$, stretching the radius-eight mask by 12% in $x$ while shrinking it reciprocally in $y$, rotating the sectors, and shifting the center within a unit cell give a range 1.04717677–1.04719058. Translating by an integer site in both directions preserves the result. At radius ten for $m=-1$, clipping the logarithm at $10^{-8},10^{-11},10^{-14}$ gives 1.0471953221, 1.0471955332, 1.0471955335. The $10^{-11}$ calculation clips 254 endpoint occupations across the two overlapping marginals. These numbers quantify stability for this expectation alone.

![Clockwise disk commutator and absolute deviations from the signed topological prediction. A finite disk in the trivial insulator can have a small nonzero response. The disk radius and the torus size are independent controls.](../figures/disk_chirality.png)

At radius four $J=1.04371017931$ for $m=-1$. The central-derivative errors are $6.22\times10^{-8},5.68\times10^{-9},5.90\times10^{-10},9.87\times10^{-11}$ at steps $0.01,0.003,0.001,0.0003$. A generic noncommuting four-mode check calculates the density and its two marginals on Fock space. It gives $J=0.0619835833696300$, within $6.0\times10^{-16}$ of the one-particle trace, and the swapped-order residual is $1.5\times10^{-16}$.

A separated test on a $W=6,L_y=24$ cylinder uses either the single boundary site or the three-site core $\{(0,0),(1,0),(1,1)\}$ inside graph buffers $\ell=1,\ldots,5$. The largest $|J|$ for the bent core is 0.02789 at $\ell=1$ with CMI 0.39063. The supplied Theorem 2 gives 63.09 there using $d_*=64$. Across all 60 tests the largest ratio to the bound is 0.000442. The raw CMI and the $5\times10^{-9}$ numerical allowance used in this finite-grid comparison are recorded separately. The large disk-sector signal and the small separated response concern different partitions of the same type of parent state.

## Boundary and bulk conditional information

All entropies in this section use natural logarithms. The strip contains $0\leq x<W$ and every periodic $y$. The distance to the core is the minimum Manhattan distance to any of its sites, with wrap in $y$ and wrap in $x$ only on the parent torus. $AB_\ell$ contains all strip sites within distance $\ell$. $C_\ell$ contains **every** other site of the same domain. Edge cores start at $(0,0)$, near-edge cores at $(1,0)$, and interior cores at $(\lfloor(W-1)/2\rfloor,0)$. Two-site cores also contain the adjacent site at $y=1$. Translations of the torus core leave its entropy invariant. Production data use one site unless specified.

![Graph buffers and nested balls](../figures/static_masks.png)

*Left to right, the dark core and orange graph buffer sit in a full torus, at a strip cut and in its interior. Blue denotes the entire exterior in each domain. Cream sites are traced out. The final panel shows nested balls for the asymmetric bound. The drawings use a common 16 × 24 parent and strip width 8.*

### Single-particle calculation

Divide the three Bloch coefficients by their Euclidean norm and form $P(k)=(1-\widehat{\mathbf d}(k)\cdot\boldsymbol\sigma)/2$. A positive-phase two-dimensional inverse Fourier transform supplies $C_{ra,r'b}$ from the displacement $r-r'$. Site, then orbital, sets the matrix order. With the Berry connection $i\langle u|du\rangle$, we take minus the sum of phases of positively oriented plaquette products of normalized forward occupied-state overlaps, divided by $2\pi$. This gauge-invariant finite-mesh calculation gives $(+1,-1,0)$ for $m=(-1,+1,+3)$. Reflection $k_y\mapsto-k_y$ reverses the sign. The deformation $d_x=0.7\sin k_x$ preserves $+1$ at $m=-1$ and reduces the sampled direct gap from 2 to 1.4. On the unperturbed model, $|\mathbf d|^2=2+m^2+2m(\cos k_x+\cos k_y)+2\cos k_x\cos k_y$ is bilinear in the cosines, so the even grids contain a global gap minimum. The atomic control has $H=\sigma_z$.

For each requested subset, take the principal covariance, diagonalize it, apply $f(t)=-t\log t-(1-t)\log(1-t)$, and sum. The implementation uses the continuous endpoint values and projects roundoff outside $[0,1]$ back to that interval. It caches subset entropies by mask. On a pure parent the smaller complementary subsystem has the same nonzero Schmidt spectrum. We separately verified the resulting $I(A:C\mid B)=I(A:C)$ identity with all entropies evaluated directly. Dense diagonalization costs $O(n^3)$ time and $O(n^2)$ storage for $n$ orbitals. Seven saved entropies reproduce both reported information measures. The dense operational floor for subtraction is $128n_R\epsilon_{\mathrm{mach}}|\log\epsilon_{\mathrm{mach}}|$, ranging from $2.95\times10^{-10}$ to $4.13\times10^{-9}$ nats on the main grids.

For longer buffers we compute the difference $[S(AB)-S(B)]-[S(R)-S(R\setminus A)]$ without subtracting extensive entropies. For $Z\supset A$, form the two local resolvents $M_Z^+(t)=[(t+C_Z)^{-1}]_A$, $M_Z^-(t)=[(t+1-C_Z)^{-1}]_A$. Integrating the scalar identity
$$
 f(v)=\int_0^\infty \log\frac{(t+v)(t+1-v)}{t(t+1)}\,dt
$$
and applying the principal-minor determinant identity gives
$$
 I(A:C_\ell\mid B_\ell)=\int_0^\infty\sum_{\pm}
   [\log\det M_R^\pm(t)-\log\det M_{AB_\ell}^\pm(t)]\,dt.
$$
Only $2\times2$ determinants are needed for one full site. For each eigenmode store its eigenvalue and the outer product of its core amplitudes. Sum the resulting spectral measure with weights $(t+\lambda)^{-1}$ or $(t+1-\lambda)^{-1}$. For the full strip, translation symmetry gives this measure from $L_y$ blocks of order $2W$. For the neighborhood diagonalize only $C_{AB_\ell}$. Integrate below $t=1$ in the logarithmic coordinate from $-40$ to zero, and above 1 in $1/t$. In the upper interval the two resolvents share their identity and linear terms. We subtract their quadratic remainders analytically and use a two-dimensional log determinant with `log1p`. Degrees 8, 12 and 16 on each subinterval check the quadrature. We use degree 12 and floor $\max(10^{-11},10\max_{k=8,16}|I_k-I_{12}|)$. Floors in this study are operational estimates. The full-order numerical data include signed results down to $-1.29\times10^{-13}$.

Particle and hole integrals agree independently by $\sigma_x H(k)^*\sigma_x=-H(-k)$. On the $64\times96$, $W=10$ strip at $\ell=40$ their difference is $3.1\times10^{-14}$ nats. Direct entropy subtraction gives $7.2646\times10^{-11}$, versus $7.3732\times10^{-11}$ from the resolvent. An independent real-axis calculation checks the widest strip itself. For real $z$ between adjacent eigenvalues of $C_Z$, inertia additivity makes the number of positive eigenvalues of $[(C_Z-z)^{-1}]_A$ equal to the difference of the full and core-deleted counting functions above $z$. The two eigenvalues of this $2\times2$ matrix are monotone on each interval. We bisect their zero crossings and integrate $f'(z)$ between crossings using its exact primitive. Particle-hole symmetry reduces the integral to $[10^{-15},1/2]$, with combined endpoint omission bounded by $4f(10^{-15})=1.42\times10^{-13}$. This procedure gives $7.37160\times10^{-11}$ for $W=44$, $\ell=40$, versus $7.36420\times10^{-11}$ at quadrature order 16 on the identical $96\times144$ torus. The direct local entropy increment from eigenvalues of the diamond and punctured diamond agrees within $4.33\times10^{-12}$. The checks are in `data/static_tail_checks.csv` and `data/static_interlacing.csv`.

### Profiles, size effects and fit windows

We computed 835 full profiles (model, geometry, size, core, width combinations) and 165 additional one-site edge CMI points. At $m=-1$ the dense grids $(L_x,L_y,W)$ run from $(16,24,6)$ to $(24,36,8)$, $(32,48,10)$ and $(36,56,12)$. At $\ell=4$ their edge CMIs are 0.00106453, 0.00107661, 0.00107716 and 0.00107719. On the largest dense grid, the parent, strip interior, depth-one and edge CMIs at this radius are 0.00118223, 0.00117201, 0.00074565 and 0.00107719. The corresponding edge MI is 0.00059759. The interior buffer is complete through $\ell=5$. At $\ell=8$, a tangential two-site core on the width-eight strip gives CMI $7.78\times10^{-6}$ versus $4.42\times10^{-6}$ for a single site. The size and placement of the core matter for the clustering hypothesis.

![Whole-exterior MI and CMI by probe depth](../figures/static_profiles.png)

*Linear plots show near-core amplitudes. Semilog plots resolve the far-exterior signal and its change with depth. The horizontal dotted line is the dense strip subtraction floor.*

We fit only positive values above the recorded floor. Linear regression in $\log I$ has equal weight per radius. For the short-window fits on the widest dense grids we use $\ell=2$ to $\min(8,W-2-\mathrm{depth})$ at the edge or depth one, and require a complete buffer for the strip interior. On a pure parent the upper endpoint is also capped below half either period. Comparing windows starting at 2, 3 or 4 with at least four resolved radii estimates fit sensitivity. The reported ranges describe deterministic variation with the window. At $m=-1$, parent MI and CMI both give $\xi=0.627$ sites (window range 0.608–0.648). Edge MI gives 0.627 (0.608–0.647) and edge CMI gives 0.701 (0.653–0.836). The interior CMI fit gives 0.609 on the single complete window 2–5. At $m=+3$, parent MI and CMI both give 0.820. The edge MI gives 0.819 and edge CMI gives 0.833. The anisotropic $m=-1$ values are 0.745, 0.742 and 0.981. On matched even grids $m=-1,+1$ and the reflected model agree in their static profiles to subtraction precision. Atomic static MI and CMI vanish exactly. The summary files include all masses, alternate fits, residuals, one-step held-out predictions and local inverse slopes.

![Static finite-size comparison and residuals](../figures/static_scaling.png)

*Top panels compare strip sizes and phases. Bottom panels show short-window fit residuals and inverse local log slopes. Coincident curves for the two chiralities follow from the model symmetries.*

### The long edge tail changes the interpretation

At $m=-1$, increasing the half-diamond buffer from $\ell=20$ to 30 and 40 gives CMI $9.5645\times10^{-9}$, $5.9511\times10^{-10}$ and $7.3642\times10^{-11}$ on the $96\times144$ parent of strip width 44. None of these neighborhoods reaches the opposite cut or wraps around $y$. At the largest radius its 1,681 sites still leave 4,655 exterior sites. On $64\times96$, $W=20$, the last value is $7.37\times10^{-11}$. At fixed width 10 we also compared circumferences 48 and 72, and at fixed circumference 72 we compared widths 10 and 16. This tests shrinkage of the traced and retained regions separately from the entropy floor.

On the widest grid the local inverse log slope grows from 1.83 sites on 10–14 to **5.16 sites on 36–40**. Over 20–40, a single exponential gives $\xi=4.11$ and log-RMS residual 0.129. An algebraic form gives exponent $-7.02$ and residual 0.0267. An exponential times $\ell^{-5.82}$ gives exponential scale 23.9 and residual 0.00235. A stretched exponential gives exponent 0.171 and residual 0.000954. The latter two families both have three parameters and only eight measured radii. Allowing each datum its full operational floor in either direction, a linear program still needs additional uniform log slack 0.136 for a single exponential and 0.0114 for a power. Both three-parameter families can fit inside the intervals. Holding out radii 36 and 40 and fitting through 33 gives relative prediction errors at 40 of −41.5%, +10.3%, −1.96% and −0.75%, in the same model order. A plateau is unresolved above the floor. These results exclude extrapolation of the short-window slope over the observed range. They leave open both a long exponential scale with a prefactor and subexponential asymptotics. The short-window fit supplies no thermodynamic Markov-length certificate.

![Long-buffer conditional information and competing fits](../figures/static_tail.png)

*The floor is $10^{-11}$ or the estimated quadrature tolerance when larger. The W=44 and W=20 isotropic curves overlap on this scale. The lower-right panel includes six-mass sweep representatives. Recorded negative roundoff remains in the raw tables.*

The trivial $m=+3$ strip has $I(A:C\mid B)=8.53\times10^{-10}$ at $\ell=16$ and $1.14\times10^{-11}$ at 20. Its 10–20 log-linear residual is 0.0159, versus 0.358 for a power law. Within the positive-Chern phase, even the scale of the long tail changes substantially. At $\ell=20$ on $36\times56$, $W=12$, the CMI for $m=-1.5$ is below the floor ($1.93\times10^{-12}$), while $m=-0.5$ gives $2.99\times10^{-7}$. At fixed $m=-1$, the anisotropy 0.7 gives $8.83\times10^{-7}$ at $\ell=30$ on width 16, compared with $5.95\times10^{-10}$ isotropically. The anisotropic value grows to $1.81\times10^{-6}$ on $80\times120$, width 36. Its asymptotic profile needs larger size checks. Static tail presence or magnitude alone does not determine chirality.

### What the finite entropic certificates imply

For a single site take $C=2\ln4$, the dimension-only upper bound on CMI. On the sampled resolved points, define $\xi_{\mathrm{grid}}=\max_{\ell>0}\ell/\log[C/(\eta_\ell+\mathrm{floor})]$. This fixes the intercept before looking at the decay. The $m=-1$ grid gives $\xi_{\mathrm{grid}}=1.6513$ and $2\pi\xi_{\mathrm{grid}}=10.3753$, with 108 entries through radius 40. The anisotropic strip gives 2.1133 and 13.2784 through radius 33. The trivial $m=+3$ gives 0.7816 and 4.9110 through 20. Opposite chiralities have different maximum sampled radii; comparing their tabulated envelope lengths across unmatched grids would be misleading. The finite-grid construction does not furnish a bound beyond its tested sizes and radii.

For the uniform static correction, we enumerated 1,092 nested triples with integer radii $1\le b<c<h<g$ and $h\le8$ or 9. For each triple the data contain both CMIs and $I(T^b:R\setminus T^c)$, with the core sizes in sites. Inserting the floor-inflated values into the dimension-independent nonlinear clustering inequality gives an uncapped optimum of 58.10 at $m=-1$, $(b,c,h)=(3,4,9)$ and $W=8$. Its three input nats are 0.0011673, 0.0052259, and 0.93554. Even the smallest uncapped correction over all masses and triples is 40.70. Thus every finite-grid estimate reduces to the trivial bound 2. None establishes a positive circuit-depth witness or a regulated butterfly-speed inequality here.

![Finite-grid envelope and static correction](../figures/static_bounds.png)

*Left, a common finite-grid edge CMI envelope including the long resolvent window. Right, optimizing over the admissible nested radii at each separation leaves the static correction above the horizontal cap of two.*

## Regulated dynamics on a cylinder

The calculations in this section use the fixed-source convention. The initial parity sits at normal coordinate $j$ and tangential coordinate 0, and the static target parity sits at $(j,y)$. Layer 0 is the left boundary of $0\le j<W$ and layer $W-1$ is the right boundary. Positive $y$ is the positive parent Fourier coordinate. A state mode has wavefunction $e^{ik_y y}$ and the Heisenberg-evolved probe vector has phase $e^{+ish}$. Its stationary phase is therefore $y/s=-\partial_{k_y} h$. For the convention with the operator at $y$ evolved, translate both insertions by $-y$ and read the fixed-source map at $-y$. The data files store all signed separations, with this reflection giving the second convention exactly. Directly evolving the probe initially at $y$ in 210 independent checks reproduces the reflected FFT contour within $9.16\times10^{-16}$. Every probe acts on one complete physical site, including the parities of its rotated single orbitals.

### Computing the fractional-power contour

For a Gaussian number-conserving state the single-particle covariance has eigenvalues $e$ and modular energies $h=\log(1-e)-\log e$. Exterior-algebra second quantization preserves products, and summing the traces on all exterior powers gives $\operatorname{Tr}\Gamma(M)=\det(I+M)$. Thus a rank-$r$ parity is $\Gamma(I-2uu^\dagger)$ for an isometry $u$. Evolve its columns by $e^{ish}$. In a faithful state the four insertions give $\det(I-C)\det[I+\prod_{j=1}^4 e^{-h/4}V_j]$ in contour order. For two insertions replace 4 by 2. Direct formation of $e^{-h/4}$ can amplify roundoff.

Use $q=2,4$, $L=(1-C)^{1/q}$ and $M=C^{1/q}$. Form a $q$-block cyclic matrix with diagonal $L$, superdiagonal $-MV_j$ and lower-left $+MV_q$. Factoring out the diagonal $L$ and eliminating the first $q-1$ blocks gives $\det(L)^q\det[I+\prod_j(L^{-1}MV_j)]$, up to a cyclic permutation. The bounded block polynomial extends to singular covariances by continuity for fixed reflections. Let $S$ denote the forward block shift with a minus sign on wrap, so $S^q=-I$. For identity reflections the matrix is $H_0=L-MS$, with determinant 1 and inverse $\sum_{k=0}^{q-1} L^{q-1-k}M^k S^k$. In the determinant lemma, the update for edge $j$ is $2\sigma_j M u_j u_j^\dagger$ in block $(j,j+1\bmod q)$, where $\sigma_j$ is negative on wrap. In zero-based indexing set $p=(i+1)\bmod q$ and $k=(j-p)\bmod q$. The reduced determinant has blocks

$$
D_{ij}=\delta_{ij}I+2\sigma_j(-1)^{\lfloor(p+k)/q\rfloor}
 u_i^\dagger (1-C)^{(q-1-k)/q}C^{(k+1)/q}u_j .
$$

For each $s$, first cache the Fourier-mode diagonal weights and take inner products of weighted probe columns. Then FFT the $k_y$ overlaps between a moving and stationary insertion for all separations at once. Finally use complex sign/log-determinants on $qr$ dimensions for each separation. With $n_k=2W$, cylinder diagonalization costs $O(L_y n_k^3)$ once, and the principal map costs per time for fixed $q,r$ scale as $O(L_y n_k+L_y\log L_y)$ plus $L_y$ small determinants. We store the real part after recording the imaginary residual. The worst residual in 88 maps was $5.93\times10^{-17}$. The largest $|F|$ was $1+9\times10^{-16}$.

For the local error restrict the *covariance* to the graph ball $AB_\ell$. Diagonalize, evolve the original probe with its marginal generator, embed the resulting columns into $R$, and transform them to the global covariance basis. Evaluate the two-factor determinant for full–full, local–local and full–local pairs. Their combination $Q_{ff}+Q_{ll}-2\operatorname{Re}Q_{fl}$ is $E^2$. Use the same global contour weights to evaluate both four-point functions. We retain the signed raw $E^2$ in the machine table. The smallest value was $-4.44\times10^{-16}$, so errors around $10^{-8}$ can be cancellation dominated. The CMI in this calculation uses the entire remaining cylinder and $d_A=4$.

### Direction, controls and probe dependence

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

### Fixed absolute thresholds and a dispersing packet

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

### Marginal flow and direct CMI bound

![Truncation versus measured-CMI and OTOC bounds](../figures/dynamics_truncation.png)

**Figure D5.** Graph balls about a single left-cut site on $(L_x,W,L_y)=(24,6,32)$. Dashed lines evaluate Theorem 3 using its actual measured CMI, while the solid lines give weighted truncation errors. The right panel tests the four-point Lipschitz bound at one fixed target. Larger times frequently meet the trivial upper cap of 2.

For $s=0.25$ the reference $m=-1$ has $(\eta,E,E_{\mathrm{bound}})=(0.021834,0.029910,1.35683)$ at $\ell=2$, $(0.00106434,0.00904784,0.678857)$ at $\ell=4$, and approximately $(4\times10^{-6},0.002238,0.181667)$ at $\ell=8$. Over the reference pure grid the largest $E/E_{\mathrm{bound}}$ is 0.236 and the largest $|F-F_{\mathrm{loc}}|/(2E)$ is 0.097 for resolved $E>10^{-6}$. Across all 11,520 rows including noise, directions, distances and cutoffs, the two maxima are 0.564 and 0.241 as upper roundings. Restricting the theorem bound to its uncapped branch gives a maximal $E/E_{\mathrm{bound}}$ of 0.060. All observed values satisfy the stated inequalities to the measured precision.

### Precision and checks

The default time generator uses $h=\log\max(1-e,10^{-11})-\log\max(e,10^{-11})$. Contour probabilities are clipped only to the physical interval $[0,1]$. This implements finite phases at deterministic modes and caps phases at nearby modes whose true logarithm is ill conditioned. On the reference cylinder 1850 of 5120 modes are within $10^{-14}$ of an endpoint. The smallest observed resolved particle/hole probability above this threshold is $1.0103\times10^{-14}$. Fock-space tests separately impose exact deterministic occupancies and vary their extension phases. Local and full weighted observables sandwich the supported blocks. For ordinary uniform approximation one can choose $K=-\log\rho$ on its support and zero on its many-body kernel.

Sweeps at cutoffs $10^{-8},10^{-11},10^{-14}$ give maximum absolute deviations of $1.23\times10^{-4}$ and $1.09\times10^{-5}$ relative to the middle cutoff for the $m=-1$ outer-layer orbital-1 map on the sampled $|s|\le12$ grid. The analogous inner-layer deviations are $1.43\times10^{-7}$ and $5.86\times10^{-8}$. For the sparse $L_y=4096$ long-time grid, outer-layer differences are $4.47\times10^{-6}$ and $4.13\times10^{-7}$. For $E$ in the baseline and trivial truncation runs the largest respective shifts are $2.97\times10^{-4}$ and $1.01\times10^{-7}$. These checks motivate absolute thresholds with measurable margins; features smaller than their systematic error cannot be interpreted as resolved fronts.

Four automated dynamics tests cover independent many-body traces, covariance restrictions of a pure Slater determinant, noncommuting rotated rank-one and rank-two parities, signed times, entropy, $Q$ invariance, direct Schatten error, the full-buffer limit and deterministic extension phases. Generic Fock versus contour discrepancies are at most $1.23\times10^{-15}$. The FFT versus direct-mode and real-space checks differ by at most $2.78\times10^{-16}$. An analytic diagonal Fock reference with particle/hole probabilities as small as $10^{-14}$ gives residual $4.17\times10^{-16}$ at cutoff $10^{-14}$ and a cutoff-induced deviation up to $1.38\times10^{-4}$.

### Gaussian noise

![Noise grid with absolute amplitudes](../figures/dynamics_noise.png)

**Figure D6.** Same orientation and fixed source as Figure D1 for $m=-1$ after independent mode mixing with maximally mixed ancillas. The model holds $C_p=(1-p)C_0+pI/2$, including on every restricted region. At $p=1$ the generator vanishes and disjoint connected OTOCs are zero.

At $s=4$ the largest $-y$ disjoint signals for $p=0,0.01,0.05,0.15,0.3,0.6,1$ are 0.05111, 0.07439, 0.08767, 0.18767, 0.35716, 0.40263 and 0, respectively. The maximizing site moves from −5 through −4 and −2 to −1 by $p=0.15$. A larger peak at the adjacent site is compatible with slower tangential propagation. The disconnected baseline changes from 0.12399 to 0.83145 by $p=0.6$. At $s=0.25,\ell=4$, the truncation error at the same seven noise levels is 0.009048, 0.006180, 0.006658, 0.006804, 0.006129, 0.003791 and 0. Finite noise neither preserves peak amplitudes nor makes their noise dependence a topological coefficient.

## From conditional information to a circuit test

Throughout, entropy is in nats, traces over Fock space are unnormalized, and modular time is dimensionless. For the density matrix of the region actually being simulated, write $K=-\log\rho$, $U(s)=\rho^{is}$, and $X(s)=U(s)^\dagger XU(s)$. An even observable on a collection of fermion modes can be treated as a local tensor-factor observable by ordering those modes together in Fock space. Disjoint even observables commute. All factorizations below use this convention.

### Two consequences of a small conditional mutual information

The supplied research note takes $D=K_{AB}+K_{BC}-K_{ABC}-K_B$, with $\operatorname{Tr}\rho D=\eta=I(A:C\mid B)$. Write $d=\min(d_A,d_C)$, $k=\sinh(\pi |s|)/\pi$ and
$$
 q_d(\eta)=\sqrt\eta\,[2+\sqrt{2\log(4d/\eta)}],\qquad q_d(0)=0 .
$$
Lemma 1 bounds $\|D\rho^{1/2}\|_2$ by $q_d$. The proof represents it by an integral of a resolvent difference. On the middle integration interval the positive relative-entropy loss controls the integral by Cauchy–Schwarz. The two tails use normalized first moments and an inverse moment bounded by $d_A^2$ in the indicated orientation. Exchanging the endpoints gives $d_C$. Centering the conditional modular generator and using the conditional-entropy variance gives Theorem 2,
$$
 |J|\le 2\log(2d^2+1)q_d(\eta).
$$
Hence a separated geometry with exact zero CMI has zero $J$. This fact alone places no restriction on the sign or size of $J$ for an adjacent three-sector disk.

For faithful states Theorem 3 compares $U$ with the ordered product $W=\rho_{BC}^{is}\rho_B^{-is}\rho_{AB}^{is}$ in the norm $\|(U-W)\rho^{1/2}\|_2\le\min(2,kq_d)$. The outer factors cancel in $W^\dagger O_A W$. The factor $k$ comes from the imaginary-power resolvent integral. Its scalar phase has modulus one and the remaining integral is bounded with the norm *inside* it. For $M=X^\dagger X$, positivity gives $\operatorname{Tr}[(\rho^{1/2}M\rho^{1/2})M]\le\|M\|_\infty\operatorname{Tr}\rho M$. Taking fourth roots gives Lemma 7, $\|X\rho^{1/4}\|_4\le \|X\|_\infty^{1/2}\|X\rho^{1/2}\|_2^{1/2}$. Expand the difference of conjugations and apply Schatten Hölder on both sides. The measured observable error therefore satisfies
$$
 E_\ell\le \|O_A\|_\infty\min\{2,2\sqrt{2}(kq_d)^{1/2}\}.
$$
With exactly singular marginals one can use the support logarithm and set $K=0$ on the kernel. The global support lies in every embedded marginal support. In a weighted conjugation the factors $U_X\rho^{1/4}$ consequently depend only on the support action of the marginal unitary. In the commutator the two log factors can likewise be moved onto the ket or bra separately. Any finite self-adjoint extension acting within the kernel gives the same weighted observables. A Gaussian choice that assigns finite values to deterministic one-particle modular energies gives one such extension, up to an irrelevant global scalar on the support. Changing a small *positive* occupation changes the target. Operator-norm simulation on all states requires a specified full-space extension and control of this difference.

For $\eta_\ell\le C_Me^{-\ell/\xi}\le1$ and fixed $A$, substituting this envelope gives a constant times
$$
 (1+\ell/\xi)^{1/4}e^{-(\ell-2\pi\xi |s|)/(4\xi)} .
$$
For a pure exponential one can replace the spatial rate by $(1-\gamma)/(4\xi)$ and the speed by $2\pi\xi/(1-\gamma)$ for every $0<\gamma<1$. This statement requires an upper envelope uniform in system size. For a complete interior buffer, the cylinder exterior is obtained from the parent exterior by partial trace, and CMI decreases by the chain rule. At a cut, tracing out part of the parent buffer also changes the conditioning system and this inference fails. For a full pure parent partition the complement equalities for the four entropies give $I(A:C\mid B)=I(A:C)$.

### A static bound uniform over the simulated observable

Here is a dimension-independent deduction with numerical constants fixed before fitting. Let $X,B$ be Hermitian contractions with disjoint supports $S_1,S_2$. For disjoint neighborhoods $R_i\supseteq S_i$ put $D_i=R_i\setminus S_i$, $Z=R\setminus(R_1\cup R_2)$, $e_i=I(S_i:R\setminus R_i\mid D_i)$, and $m=I(R_1:R_2)$. Set $P=\rho_{R_1}\otimes\rho_{R_2}$. The joint defect $e=I(S_1 S_2:Z\mid D_1D_2)$ satisfies $e\le e_1+e_2$. Indeed expand $e=I(S_1:Z\mid D_1D_2)+I(S_2:Z\mid S_1D_1D_2)$. Expand $e_1=I(S_1:D_2 Z S_2\mid D_1)$ in that order and $e_2=I(S_2:D_1 S_1 Z\mid D_2)$ in that order. The two terms of $e$ appear among nonnegative summands.

Li–Firanko–Hsieh Theorem 9′, Eqs. (66), (161)–(162), gives for every operator $O$ on a core
$$
 0\le L_{p}(O,\rho_{\mathrm{core+buffer}})-L_p(O,\rho)\le3\|O\|_\infty e_{\mathrm{core}}^{p/2},\qquad
 L_p(O,\rho)=\|\rho^{p/2}O\rho^{p/2}\|_{1/p}.
$$
Here $0<p\le1$. Their Bures recovery distance is at most $\sqrt{e_{\mathrm{core}}}$ when the information is expressed in nats. The constant has no Hilbert-space dimension or eigenvalue dependence. We now state the additional polarization, product approximation, and support estimates needed for the particular regulated OTOC. [Li–Firanko–Hsieh v2, Sec. IV and Appendix C](https://arxiv.org/html/2605.00088v2)

Define $N(O)=L_{1/4}(O,\rho)^4$. Let $H=\rho^{1/8}X\rho^{1/8}$, $Y=\rho^{1/8}B\rho^{1/8}$. In the sum of the two real fourth moments for $H\pm Y$, odd words cancel and the even mixed terms are $8\operatorname{Tr}H^2Y^2+4\operatorname{Tr}HYHY$. For $H\pm iY$ the corresponding terms are $8\operatorname{Tr}H^2Y^2-4\operatorname{Tr}HYHY$. Pure fourth powers cancel on subtraction. Consequently
$$
 F_\rho(X,B)=[N(X+B)+N(X-B)-N(X+iB)-N(X-iB)]/8 .
$$
The fourth-power Lipschitz constant on $[0,\|O\|_\infty]$ is $4\|O\|_\infty^3$. Each polarized operator has norm at most two, giving $|F_\rho-F_{\rho_{R_1R_2}}|\le96(e_1+e_2)^{1/8}$.

For the next replacement, Pinsker in nats gives $\|\rho_{R_1R_2}-P\|_1\le\sqrt{2m}$. Twice applying the square-root inequality for positive matrices (or the trace-ideal fractional-power inequality) gives $\|\omega^{1/4}-\tau^{1/4}\|_4\le\|\omega-\tau\|_1^{1/4}$. Telescoping the four density powers in $F$ and bounding the other three powers in Schatten 4-norm by one costs at most $4(2m)^{1/8}$. In the product state the trace factors into $Q_{\rho_{R_1}}(X)Q_{\rho_{R_2}}(B)$. Finally $Q_\rho(O)=L_{1/2}(O,\rho)^2\le1$, so returning these two local factors to the original state costs at most $6(e_1^{1/4}+e_2^{1/4})$. Thus the static bound used in the experiments is
$$
 \boxed{\quad |G_\rho(X,B)|\le H(e_1,e_2,m)=
 \min\{2,96(e_1+e_2)^{1/8}+4(2m)^{1/8}+6(e_1^{1/4}+e_2^{1/4})\}.\quad}
$$
The trivial bound follows from $|F|,|Q_XQ_B|\le1$. For $e_1+e_2\le1$ the terms with exponent $1/4$ can be absorbed into a constant times $(e_1+e_2)^{1/8}$. For larger $e_1+e_2$ the cap suffices. This proves the proposed scaling, although its constants and fractional powers can make it ineffective even for small information tails.

To apply this bound to *all* initial supports $S$ a distance at least $g$ from a fixed probe on $T$, take $R_1=R\setminus T^c$, $R_2=T^b$ for graph neighborhoods $T^j$ and $0<b<c<h<g$. Put $H_0=T^h\setminus T^c$, $P_0=(R\setminus T^h)\setminus S$. Then
$$
 I(T^c:R\setminus T^h\mid H_0)=I(T^c:P_0\mid H_0)+I(T^c:S\mid H_0 P_0)\ge e_1 .
$$
The other two numbers are exactly $e_2=I(T:R\setminus T^b\mid T^b\setminus T)$ and $m=I(T^b:R\setminus T^c)$. Take the minimum over admissible triples and use two if none exist. This gives a nonincreasing finite-system χ bound for every such $S$ and every contraction on it. To obtain a vanishing *uniform* tail one needs control of these entropies for successively larger cores. For instance one can first fix $b$ large enough for the microscopic CMI, then $c$ large enough for the MI of the now fixed $T^b$, then $h$ for the CMI of the now fixed $T^c$, each uniformly in the total size. This order proves decay without assuming that all three radii can be chosen proportional to the gap. A numerical floor is an uncertainty in the information input and cannot establish a zero tail.

### From a measured front to ordinary depth

Write $A_X=\rho^{1/4}X\rho^{1/4}$, so $F=\operatorname{Tr} A_X B A_X B$, $Q=\|A_X\|_2^2$, $\|A_X\|_2\le1$. Telescoping the two $X$ factors and applying Hilbert–Schmidt Cauchy–Schwarz gives $|\Delta F|\le2\|A_{X-X'}\|_2$. The same factor two bounds $|\Delta Q|$, hence $|\Delta G|\le4\|A_{X-X'}\|_2\le4\|X-X'\|_\infty$. At separation $r$ an actual marginal-flow observable is supported in $A^\ell$. For each $\ell<r$,
$$
 |G(O_A(s),B)|\le 4E_\ell(s)+\chi_B(r-\ell).
$$
The direct measured-CMI bound on $E_\ell$ can replace $E_\ell$ in this display. For a uniformly vanishing χ and a size-uniform exponential CMI envelope, take $r$ growing at any speed larger than $2\pi\xi$ and put $\ell$ on an intermediate ray. Both terms vanish. Hence sufficiently distant fixed-threshold crossings have upper limiting speed at most $2\pi\xi$. A sequence of finite-size ridge fits cannot establish those hypotheses.

Let the target on the full Fock space have a specified kernel extension. If a depth-$D$ local circuit satisfies $\min_\phi\|V-e^{i\phi}U\|_\infty\le\epsilon$, the Heisenberg observable error is at most $2\epsilon$ in ordinary norm. A layer of disjoint gates of diameter at most $a$ enlarges the support by at most $a$ in the architecture graph metric. Thus
$$
 |G(O_A(s),B)|\le8\epsilon+\chi_B(r-aD),\qquad r>aD .
$$
For a measured lower signal bound $\delta>8\epsilon$, any candidate depth with $r-aD>0$ and $\chi_B(r-aD)<\delta-8\epsilon$ is excluded. If for every integer $g\ge R_0\ge1$ this strict inequality holds, one has $aD>r-R_0$, hence $D\ge\lfloor(r-R_0)/a\rfloor+1$ for integer $D$. For channel error $\|\mathcal V-\mathcal U\|_\diamond\le\epsilon_\diamond$ (unhalved), trace/operator duality bounds the Heisenberg error by $\epsilon_\diamond$, giving $4\epsilon_\diamond$ in the same test. The test holds for each chosen finite self-adjoint kernel extension. Every such block-diagonal extension has the same supported action and the same measured $G$, although extensions may differ appreciably in full-space operator norm. The metric permits any bulk shortcut allowed by the gate graph. A separate computation of one correlator, a block-encoding query count, and a uniform lattice depth each describe different resources.

A conditional local-observable algorithm would select a radius with a justified $E_\ell$, obtain an oracle for the *actual* marginal, and implement the local flow to a separately budgeted ordinary-norm error. The latter requires marginal spectral information and oracle construction. For a faithful Gaussian marginal the smallest many-body eigenvalue is $\prod_j \min(\nu_j,1-\nu_j)$. Even if the radius is small, this inverse can be large. To estimate the regulated correlator one must additionally prepare or implement its fractional density weights and control sampling error. Local truncation alone supplies neither a full-space unitary approximation nor a cost bound for these operations.

### A uniform Gaussian MI bound including the pure parent

The model yields a stronger conclusion for ordinary MI than finite-grid fitting alone. At each fixed gapped parameter the occupied-band projector is analytic in a complex momentum strip around the real Brillouin torus. In fact the trigonometric vector $\mathbf d$ has $\mathbf d\cdot\mathbf d>0$ on the compact real torus, so the principal square root of $\mathbf d\cdot\mathbf d$ continues to a sufficiently narrow complex strip. Shifting Fourier contours gives exponential decay of the infinite-lattice kernel. Finite-torus sampling periodizes this kernel. Consequently for some $\mu>0$ there is a system-size-independent weighted absolute row-sum bound
$$
 \max_i\sum_j |C_{ij}| e^{\mu d(i,j)} \le K .
$$
The column bound follows by Hermiticity. Restriction to a strip of width at most half the parent circumference preserves this estimate in the cylinder graph metric. An onsite admixture of the identity preserves it as well.

For any separated regions $A,C$ a distance $g$ apart, set $H_1=C_{AC}$ and $H_0=C_A\oplus C_C$. If $r_A$ counts single-particle modes in $A$, $\Delta=H_1-H_0$ has rank at most $R_*=2r_A$, and the Schur row/column-sum estimate gives $\|\Delta\|_\infty=\|C_{A,C}\|_\infty\le K e^{-\mu g}$. Write $\varepsilon=\|\Delta\|_1\le R_* K e^{-\mu g}$. The difference of eigenvalue counting functions $\zeta(t)=\#\{\lambda(H_1)>t\}-\#\{\lambda(H_0)>t\}$ satisfies $|\zeta|\le R_*$ by rank interlacing, and $\int|\zeta|\,dt\le\varepsilon$. For the latter, $H_+=H_0+\Delta_+=H_1+\Delta_-$ dominates both matrices, where $\Delta_\pm$ are the positive and negative parts. Each positive shift changes the integral of its counting function by its trace. The triangle inequality gives the claimed integral bound.

For $h(t)=-t\log t-(1-t)\log(1-t)$ the entropy change is the integral of $h'(t)\zeta(t)$. Although $h'$ diverges at zero and one, it is integrable. Its absolute value is symmetric and decreases toward the center. The integral of $|h'\zeta|$ is largest when the allowed mass of $|\zeta|$ fills intervals at each endpoint to height $R_*$. Therefore
$$
 I(A:C)=\operatorname{tr}[h(H_0)-h(H_1)]\le
 2R_* h\!\left(\min\!\left\{\tfrac12,\tfrac{K}{2}e^{-\mu g}\right\}\right).
$$
This proves a bound of order $r_A(1+g)e^{-\mu g}$ with no exterior-size dependence. It applies to edge MI even at zero noise. Purity gives the same upper bound on the complete parent CMI. When a buffer lies entirely inside the retained cylinder, discarding the parent region outside the cylinder decreases that CMI, giving an interior bound as well. Truncating a buffer at a cut changes the conditioning algebra, leaving the pure-parent cylinder-edge CMI question open. The proof supplies existence of an exponential envelope for the specified MI profiles. It does not determine the optimal exponent measured in the profiles.

## A computable uniform static correction for a parity target

This section derives a static bound for the actual Gaussian state used in the simulations. The target $B$ is the parity of a single orbital, and the tested operator $X$ may be **any** Hermitian parity-preserving contraction outside a graph ball around $B$. In particular $X$ can change particle number, be highly non-Gaussian, and act on many disconnected sites. This choice covers the Heisenberg image of the source under every parity-preserving circuit in the depth question. The bound uses a Gaussian computation on the state and the fixed target, with no hypothesis about an optimizing exterior observable. The derivation here does not assert priority.

### From a fourth moment to a local approximation to a purification

Let $Y=\rho^{1/2}$, $Z=\rho^{1/4}B\rho^{1/4}$ and $q=\operatorname{Tr} Z^2=Q(B)$. Column-pair vectorization $|M\rangle\!\rangle=\sum_{ij}M_{ij}|i\rangle|j\rangle$ gives normalized vectors $\psi=|Y\rangle\!\rangle$ and $\phi=|Z\rangle\!\rangle/\sqrt q$ for $q>0$. For $q=0$ the connected correlator vanishes. Trace cyclicity gives exactly

$$
G(X,B)=q\left[\langle\phi|X\otimes X^T|\phi\rangle-
                 \langle\psi|X\otimes X^T|\psi\rangle\right].
$$

Suppose $U_g$ acts on the two copies of sites at graph distance strictly less than $g$ from $B$, and is an even fermionic unitary in the doubled representation. It commutes with the doubled image of every allowable exterior $X\otimes X^T$. Using the trace distance of two pure states yields

$$
|G(X,B)|\le \chi(g)=2q\sqrt{1-|\langle\phi|U_g|\psi\rangle|^2}.
$$

The particle–hole identification on the second copy requires care. In a fixed mode ordering, use the second-copy change of basis
$T|J\rangle=(-1)^{\sum_{j\in J}j-|J|(|J|-1)/2}|J^c\rangle$ with zero-based mode indices. Expansion in minors shows $(I\otimes T)|\Gamma(M)\rangle\!\rangle$ is proportional to the Slater state with occupied columns $\binom{M}{I}$. The ordering phase is exactly the sign of moving the chosen physical-particle columns to the front. The linear sign is a product of onsite phases. The quadratic number sign equals $i^{N}$ times a phase constant in each parity sector. On conjugating an even operator this has the same effect as the product of onsite rotations $i^N$. Bit complementation conjugates a fermion in position $j$ into $(-1)^j$ times its adjoint. Transposition reverses the order of each monomial, with $c_j^T=c_j^\dagger$ in the occupation basis. Thus $T X^T T^\dagger$ belongs to the even algebra on the *same* sites. Even operators on disjoint mode sets commute, independently of how Jordan–Wigner strings for individual odd operators run through other sites.

### One occupied orbital rotation

Work in the eigenbasis of $C$, write $a=\sqrt C$, $b=\sqrt{1-C}$ and let $u$ be the normalized target orbital. The normalized occupied isometry for $\psi$ is $P=\binom{a}{b}$ and an orthogonal isometry is $P_\perp=\binom{b}{-a}$. Define

$$
f=(ab)^{1/2}u,\quad \nu=f^\dagger f,\quad
\alpha=1-2u^\dagger C u,\quad q=\alpha^2+4\nu^2 .
$$

For faithful $C$ the graph matrix for $\phi$ is that for $(a/b)^{1/2}(I-2uu^\dagger)(a/b)^{1/2}$. Multiply its occupied columns on the right by $b$ and decompose along $P,P_\perp$. Their projected coefficients are $I-2w f^\dagger$ and $-2 f f^\dagger$, where $w=a(a/b)^{1/2}u$ and $f^\dagger w=u^\dagger C u$. For $f^\dagger z=0$ the occupied column $Pz$ is unchanged. After projection off these unchanged columns, the remaining normalized column is proportional to $\alpha A-2\nu D$, where $A=Pf/\sqrt\nu$, $D=P_\perp f/\sqrt\nu$. Taking its norm gives the stated $q$ (equivalently the two-factor contour). The corresponding rotation is $\exp(\theta K)$ with $K=AD^\dagger-DA^\dagger$, and $\theta=\operatorname{atan2}(2\nu,\alpha)$ reduced modulo $\pi$ to $[-\pi/2,\pi/2]$. Changing the sign of the column changes only a global Slater phase. These bounded formulas extend to deterministic modes by continuity when $q>0$. If $\nu=0$ the two vectorized states agree up to phase for $q>0$.

With $P_g$ the one-particle projection onto both copies of the strict graph ball, use $U_g=\Gamma[\exp(\theta P_g K P_g)]$. The relative rotation $\exp(-\theta K)\exp(\theta P_gKP_g)$ differs from identity only on the at most four-dimensional span of $A,D,P_gA,P_gD$. Let $H$ be an orthonormal basis for this span and $V$ the relative rotation restricted to it. The Slater overlap is

$$
|\langle\phi|U_g|\psi\rangle| =
|\det[I+(V-I) H^\dagger PP^\dagger H]| .
$$

This gives a small determinant for each $g$. A separate upper bound avoids subtraction near unit overlap. Duhamel's formula and $\|d\Gamma(H)\|_\infty\le \|H\|_1$ for anti-Hermitian $H$ give the pure-vector distance at most $|\theta|\|K-P_gKP_g\|_1$. Splitting each rank-one term into a tail in its first and then second factor gives
$\|K-P_gKP_g\|_1\le2(\|(I-P_g)A\|+\|(I-P_g)D\|)$. The trace distance is at most twice this vector distance. Thus a second uniform bound is

$$
\chi_{\mathrm{tail}}(g)=4q|\theta|\left(\|(I-P_g)A\|+\|(I-P_g)D\|\right).
$$

We take the smallest of $2q$, the overlap bound and the tail bound. Each previously computed smaller-radius bound also holds at larger $g$, so the running minimum is valid. The overlap-based computation adds $10^{-12}$ inside the square root to cover observed floating-point cancellation. The tail calculation adds $10^{-12}$ to the sum of norms. These numerical allowances have independent ED and tail-norm checks. They are not formal interval arithmetic.

There is also a qualitative thermodynamic conclusion. For uniformly gapped finite-range parent Hamiltonians the occupied projector is uniformly exponentially local, as follows here by analytic continuation of the gapped Bloch projector to a fixed momentum strip. Its compression to $R$ remains uniformly approximable in operator norm by finite-range matrices. The entries of $A,D$ before division by $\sqrt\nu$ are $C^{3/4}(1-C)^{1/4}u$ and $C^{1/4}(1-C)^{3/4}u$, up to signs. Both scalar functions are continuous on $[0,1]$. Approximate each uniformly by a polynomial of fixed degree, and approximate $C$ by a bounded finite-range matrix in each polynomial. The resulting orbitals have finite support with norm errors tending to zero uniformly in system size. The factor $q|\theta|/\sqrt\nu$ is bounded because $|\theta|\le\pi |\sin\theta|/2$ and $|\sin\theta|=2\nu/\sqrt q$. This proves a uniformly vanishing static tail for this target in the gapped free model, including $p=0$. It does not supply a measured exponential rate for the thermodynamic tail. The CMI decay assumption for the boundary remains a separate question.

### Finite spectral precision in the signal

For the moving rank-one parity, exact and capped modular phases differ only in the treated tail of the numerical covariance spectrum. Put $d=\sqrt{C(1-C)}$ and $w=u^\dagger d u$. The two evolved parities have the same one-point mean. Gaussian contraction of their bilinear difference gives a particularly simple weighted norm,

$$
E_{\mathrm{phase}}^2=8\left[w^2-|u_{\mathrm{true}}^\dagger d u_{\mathrm{cap}}|^2\right].
$$

The total weight $a_t=\sum_{\min(e,1-e)<\mathrm{cut}}\sqrt{e(1-e)}\,|u_e|^2$ bounds the unresolved contribution regardless of phase. The inner product magnitude is at least $\max(0,w-2a_t)$. Consequently $2\sqrt{8[w^2-\max(0,w-2a_t)^2]}$ bounds the four-point error. Both flows commute with the state and preserve $Q$ exactly, so the same number bounds the connected error. Deterministic modes have zero weight. The support compression of the moving operator is independent of the finite self-adjoint choice on the many-body kernel. We quote the full operator-norm task with $K=0$ on the kernel as a definite extension. The regulated obstruction holds for any choice preserving the support.

On the $m=-1$, $W=10$, $L_y=4096$ cylinder the default $10^{-11}$ cap gives a guard of 0.00051725 including an additional $10^{-8}$ numerical allowance. On every investigated $p>0$ state with $p<1$, the eigenvalues are bounded between $p/2$ and $1-p/2$, the cap is inactive, and the allowance is $10^{-8}$. The guard is an analytic bound conditional on the supplied numerical covariance and its spectral decomposition. Floating-point errors in constructing the covariance have independent precision, reversal and Fock-space checks.

### Ordinary geometric depth on finite cylinders

For a nearest-neighbor circuit of depth $D$ on cylinder sites, the source parity at site distance $r$ from the target is carried onto a support of target distance at least $r-D$. This metric permits all shortcuts through the cylinder interior. If $\min_\varphi\|V-e^{i\varphi}U(s)\|_\infty\le\epsilon$ and $r-D\ge g$, the measured full-flow amplitude must satisfy $|G|\le8\epsilon+\chi(g)$. A measured signal exceeding this sum after subtracting its error guard certifies $D\ge r-g+1$. More generally for causal radius $aD$ the integer bound is $D\ge\lfloor(r-g)/a\rfloor+1$. The same proof with channel diamond distance $\epsilon_\diamond$ gives $4\epsilon_\diamond+\chi(g)$ because the Heisenberg operator error is at most $\epsilon_\diamond$.

| State and time | $y$ | Capped measured magnitude | Signal guard | $g$ | Uniform correction | Operator-norm tolerance | Minimum depth |
|---|---:|---:|---:|---:|---:|---:|---:|
| $m=-1$, pure parent, $s=128$ | −135 | 0.01076993 | 0.00051726 | 8 | 0.00055560 | 0.001 | 128 |
| $m=-1$, pure parent, $s=160$ | −168 | 0.00900907 | 0.00051726 | 10 | 0.00011823 | 0.001 | 159 |
| $m=-1$, pure parent, $s=448$ | −468 | 0.00489018 | 0.00051726 | 10 | 0.00011823 | 0.0005 | 459 |
| $m=-1$, pure parent, $s=512$, tail-norm bound only | −536 | 0.00424468 | 0.00051726 | 8 | 0.00218929 | 0.0001 | 529 |
| $m=-1$, $p=0.01$, $s=7.5$ | −8 | 0.04139858 | 0.00000001 | 3 | 0.02529646 | 0.001 | 6 |
| $m=+3$, pure parent, $s=11$ | +8 | 0.01413967 | 0.00005370 | 5 | 0.00511768 | 0.001 | 4 |

Pure $m=-1$ rows here use $(L_x,W,L_y)=(32,10,4096)$. The last two rows use $(32,10,256)$. The trivial example also witnesses a positive depth. These are finite-instance, accuracy-dependent lower bounds evaluating a proved inequality numerically. They do not require identifying an asymptotic butterfly speed. In particular the strong $s=512$ depth row uses ordinary accuracy $10^{-4}$ and amplitudes below the separate front-analysis threshold 0.005. The result relies on a computable correction uniform in all exterior even contractions. A two-site fitted background does not provide that quantifier. Oracle queries, sampling a four-point function, gate count and a worst-case many-body speed are separate questions.

![Static purification envelope and minimum depth](../figures/dynamics_depth.png)

**Figure P1.** The left panel gives the uniform correction for all even contractions outside a ball centered on orbital 1. The numerical flattening in the pure curve at large separation is included. The right panel shows the best regulated certificate over the sampled distances and radii at each time on the $W=10,L_y=4096$ cylinder. Zero means no certificate at that accuracy and time.

As an independent check we built the two vectorizations in Fock space, including the signed Hodge map, on a generic four-mode state. We chose an exterior supported on the disconnected set $\{0,2\}$ with number-changing pair creation and annihilation, hopping and number terms. The regulated identity differed by $3.65\times10^{-17}$ and the local-rotation overlap by $6.67\times10^{-16}$. Another test compares the phase-guard Wick identity and actual contours on states with exact and nearly deterministic modes. Reproduce the envelopes and optimized depth table with `python3 scripts/run_purification.py` after generating the cylinder maps.

### Independent reconstruction of the long-time benchmark

An independent calculation used the occupied **and empty** Bloch spinors at each $k_y$. For each band the $20\times32$ factor consists of the spinor components times $e^{ik_x j}/\sqrt{32}$ for $j=0,\ldots,9$. The squared singular values of the occupied factor give small $\lambda$ directly, and those of the empty factor give small $1-\lambda$ directly. Left singular vectors were used for $\lambda<1/4$ and $\lambda>3/4$, respectively, with a Hermitian eigensolve in the middle. Computing the contour at the single specified pair gave $|G|=0.01076992829$ at cutoff $10^{-11}$ and $0.01076959862$ at $10^{-29}$, where the phase guard was $6.29\times10^{-10}$. A QR-based overlap using the two independently resolved probabilities gave $\chi(8)=0.00055558171$. These numerical differences are small compared with the positive exclusion margin. This check uses double precision and supplies no machine-verified interval enclosure.

## Optimizing the local-flow comparison

For each signed separation on the $24\times32$, $W=6$ cylinder we minimized $4E_\ell+\chi(r-\ell)$ over the actual allowed integer buffers $0\le\ell\le8$, $\ell<r$. The fixed probe is orbital-1 parity. Here $\chi$ is the independently evaluated Gaussian purification bound for this same finite cylinder. The second comparison replaces $E$ by the note's theorem evaluated at the measured CMI, with an additive $10^{-9}$ entropy allowance. The third uses the exponential profile anchored at $2\log4$ that envelopes the resolved finite grids, enlarging its length as needed to include the truncation grid. All 960 signed, time- and parameter-specific comparisons satisfy the three bounds numerically. The direct-$E$ comparison includes $10^{-12}$ in squared-error units for subtraction uncertainty.

At $m=-1,p=0,s=0.25,y=-12$ the observed $|G|=1.57\times10^{-8}$. The optimized upper values are 0.01729 using $E$ ($\ell=7$), 0.74020 using measured CMI ($\ell=8$), and 5.43997 before capping at 2 using the fitted-grid envelope ($\ell=8$). At $s=1,y=-12$ the observed value is $4.90\times10^{-6}$ and the measured-$E$ result is 0.07318. The corresponding raw direct-theorem upper value, 2.66322, already exceeds the trivial bound. This comparison tests the bounds with an independently controlled static term. Agreement with a finite-grid upper estimate permits very different ridge and threshold speeds. [Optimized finite-cylinder comparisons](../data/optimized_cones.csv)

For the six additional masses, the same fixed-source orbital-1 contour was evaluated for $-12\le s\le12$ on the $W=10,L_y=256$ cylinder. Within the $C=+1$ phase the negative-direction peak at $s=4$ is 0.07819 at $m=-1.5$, 0.05111 at $m=-1$, and 0.01546 at $m=-0.5$. At $m=+4$ the two directional peaks are 0.00728 and 0.01370 despite zero Chern number. The additional 144 marginal-flow comparisons have maximum $E/E_{\mathrm{bound}}=0.201$ (rounded up). The parameter atlas includes raw $F$, $F_d$, signed/absolute $G$, temporal change, and the reversed-insertion convention for each mass and noise setting. [Parameter atlas](../figures/parameter_atlas.pdf)

## Positive noise, entropic locality, and a second depth test

Mix each physical mode with an independent half-occupied fermion mode by an onsite number-conserving beam splitter, with system amplitude $\sqrt{1-p}$ and ancilla amplitude $\sqrt p$. Zero initial cross-covariance gives $C_p=(1-p)C_0+pI/2$. The channel commutes with restriction. For $p>0$, all marginal one-particle occupations lie in $[p/2,1-p/2]$. At $p=1$ the state is maximally mixed and its modular Heisenberg action is the identity. The unperturbed parent band Chern number still labels this experimental family. No mixed-state Chern or central-charge assignment is made.

At radius eight, the $m=-1$ disk commutator for $p=0,0.01,0.05,0.15,0.3,0.6,1$ is respectively 1.047186, 0.917834, 0.683046, 0.395240, 0.185456, 0.029071, and zero. The boundary CMI of a one-site core at $\ell=4$ on the $16\times24$, $W=6$ cylinder falls from 0.00106453 to 0.00052087 at $p=0.05$ and 0.00006331 at $p=0.6$. The corresponding MI is 0.00058058, 0.00045998 and 0.00006293. The raw maximally mixed CMI is $2.84\times10^{-14}$. Changes to the propagation amplitudes also depend on the probe and the disconnected baseline.

### A size-uniform exponential bound for each fixed positive noise level

For this Gaussian family one can prove exponential MI and CMI decay near the cut at every *fixed* $0<p<1$. This deduction uses a uniform gap to deterministic one-particle occupations. The following argument is related to the trace-power expansion of Negari et al., whose Section V gives a polynomial CMI bound under MI clustering in a more general Gaussian setting. [Negari et al., v1](https://arxiv.org/html/2610.01860v1)

Set $Q=I-2C_p$ and $q=1-p<1$. Every principal compression $Q_X$ has norm at most $q$. For some $\mu>0$ the absolute weighted row sum $K_\mu=\max(1,\sup_i\sum_j |Q_{ij}|e^{\mu d(i,j)})$ is finite uniformly over the tori. Indeed, the Bloch projector of a fixed gapped QWZ Hamiltonian is analytic in a complex neighborhood of the real momentum torus. Shifting Fourier contours gives exponential decay of its infinite-lattice kernel. The sampled torus kernel is its periodization, which preserves the row-sum bound for a smaller $\mu$. Restriction can only lower the sum. We use $W\le L_x/2$, for which pairwise graph distances inside the strip agree with the parent torus metric.

Binary entropy has the absolutely convergent trace expansion
$$
 S(X)=n_X\log2-\sum_{n=2,4,\ldots}\frac{\mathrm{tr}\,Q_X^n}{n(n-1)}.
$$
In the CMI combination, the dimension terms cancel. The trace combination at power $n$ keeps exactly the closed walks in $ABC$ that visit both $A$ and $C$. Write $g=\mathrm{dist}(A,C)$ and $r_A$ for the **number of orbitals** in $A$. For short walks, mark a visit to $A$ in at most $n$ ways. The closed walk travels distance at least $2g$. Taking absolute values and summing the products of weighted matrix elements bounds the trace combination by $nr_A K_\mu^n e^{-2\mu g}$.

For long walks pair the traces on $ABC$ and $BC$, and likewise on $AB$ and $B$. Deleting $A$ by a zero-padded compression changes a matrix by rank at most $2r_A$ and norm at most $2q$. Telescoping powers and using the trace norm of that change bounds each pair by $4r_A n q^n$. Pick $\alpha>0$ with $\alpha\log K_\mu<\mu$, and split the series at $n=\lfloor\alpha g\rfloor$. The short sum is bounded by a constant times $r_A(1+g)e^{-\mu g}$, the long sum by a constant times $r_A q^{\lfloor\alpha g\rfloor}$. Absorbing the polynomial gives $I(A:C\mid B)\le C(p)r_A e^{-\gamma(p)g}$ for some positive $\gamma(p)$ independent of sizes and sets. Taking the whole domain to be $A\cup C$ with empty $B$ gives the MI statement. Core growth in the asymmetric neighborhoods costs only a polynomial on this lattice. These bounds thus also imply a size-uniform vanishing static regulated tail for even contractions under the support assumptions above. No numerical value of the conservative asymptotic rate is needed or claimed. The large-power estimate loses its exponential decay at $p=0$. This argument leaves the pure-parent boundary question open.

### An ordinary operator-norm lower bound on a faithful cylinder

A second diagnostic is available for rank-one parity probes. Restrict the exact full-space commutator of evolved and unevolved parities to the one-particle sector. The one-particle parities are reflections about unit vectors $u=e^{ish_R}|0\rangle$ and $v=|x\rangle$. In their two-dimensional span, put $z=|\langle v,u\rangle|$. Direct evaluation gives
$$
 \|[I-2uu^\dagger,I-2vv^\dagger]\|_\infty=4z\sqrt{1-z^2}.
$$
This is a lower bound on the full Fock-space norm. A range-one circuit of depth $D<r$ has zero commutator with the target site. If it approximates the modular unitary modulo phase to ordinary norm $\epsilon$, its evolved probe and the exact probe differ by at most $2\epsilon$, so the exact commutator is at most $4\epsilon$. The witness uses the operator norm directly and needs no static-clustering correction or number-conserving assumption on the circuit. Even fermionic gates, wire locality on the cylinder, and disjoint gates per layer suffice.

At $m=-1,p=0.05,s=8,y=-19$ on the $W=10,L_y=128$ cylinder we find $z=0.01233554242$ and the commutator lower bound 0.04933841544. At $W=6,L_y=64$ the value differs by less than $10^{-10}$. For $\epsilon=0.01$ the threshold is 0.04, so **depth at least 19** is required on either finite cylinder. A path through the interior cannot shorten the periodic tangential graph distance 19. The noisy state is faithful and every occupation is at least 0.025 away from a logarithmic endpoint. This is a finite-instance numerical witness with a 0.00934 margin, independently tested against dense one-particle evolution on a smaller lattice. It does not rely on the late-time dispersion or certify a thermodynamic scaling law. At that same point $G=-9.68\times10^{-6}$, far below $8\epsilon$. The requested quarter-regulated witness and this ordinary commutator have quantitatively different sensitivities.

![Local noise suppresses the disk response. On the right the ordinary commutator gives a depth exclusion wherever the two finite-cylinder curves lie above the dashed line. The plotted ordinate is independent of the regulated contour.](../figures/noise_and_depth.png)

## Parameter index

The two length columns give short-window exponential fits in sites for a single-site core. The column marked “edge” is CMI to the full exterior. The parent column equals both MI and CMI by purity. The final columns are disjoint fixed-source maxima of the absolute connected signal on each side at $s=4$. A dash means no fit was used. The longer noiseless edge scans do not determine an asymptotic length. No model has an identified asymptotic fixed-absolute-threshold velocity in these runs. The atomic and $p=1$ disjoint signals vanish identically. The [machine-readable parameter index](../data/parameter_summary.csv) includes each setting’s sizes, MI estimates, fit windows and spans, bounds, precision controls, and front status.

| Parent | $p$ | $C$ | Gap | Disk $J$ | Parent length | Edge length | $-y$ peak | $+y$ peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| −1 | 0 | 1 | 2 | 1.047 | 0.627 | 0.701 | 0.05111 | 1.664e-06 |
| +1 | 0 | -1 | 2 | -1.047 | 0.627 | 0.659 | 1.664e-06 | 0.05111 |
| +3 | 0 | 0 | 2 | -2.125e-08 | 0.820 | 0.833 | 0.006968 | 0.02275 |
| reflected −1 | 0 | -1 | 2 | -1.047 | 0.627 | 0.659 | 1.664e-06 | 0.05111 |
| deformed −1 | 0 | 1 | 1.4 | 1.047 | 0.745 | 0.981 | 0.02391 | 0.0004353 |
| atomic | 0 | 0 | 2 | -0 | — | — | 0 | 0 |
| −1.5 | 0 | 1 | 1 | 1.047 | 0.690 | 0.637 | 0.07819 | 3.809e-07 |
| −0.5 | 0 | 1 | 1 | 1.047 | 0.990 | 0.944 | 0.01546 | 6.628e-05 |
| +0.5 | 0 | -1 | 1 | -1.047 | 0.990 | 0.944 | 6.628e-05 | 0.01546 |
| +1.5 | 0 | -1 | 1 | -1.047 | 0.690 | 0.637 | 3.809e-07 | 0.07819 |
| +2.5 | 0 | 0 | 1 | -3.782e-05 | 1.229 | 1.178 | 0.00602 | 0.03428 |
| +4 | 0 | 0 | 4 | -2.891e-11 | 0.545 | 0.547 | 0.00728 | 0.0137 |
| −1 | 0.01 | 1 | 2 | 0.9178 | — | — | 0.07439 | 6.614e-05 |
| −1 | 0.05 | 1 | 2 | 0.683 | — | — | 0.08767 | 0.0001238 |
| −1 | 0.15 | 1 | 2 | 0.3952 | — | — | 0.1877 | 0.004148 |
| −1 | 0.3 | 1 | 2 | 0.1855 | — | — | 0.3572 | 0.01205 |
| −1 | 0.6 | 1 | 2 | 0.02907 | — | — | 0.4026 | 0.001123 |
| −1 | 1 | 1 | 2 | -0 | — | — | 0 | 0 |

Disk radius is 12 at $p=0$ and eight at $p>0$. For direct noise comparisons use radius eight throughout, as in the noise section. $C$ and the direct gap always describe the periodic *parent Hamiltonian*.

## Validation and numerical precision

The production algorithms use momentum-sector or real-space one-particle covariances. Tests construct explicit Fock matrices only on small systems. Error figures below are absolute.

| Comparison | Result or acceptance criterion |
|---|---|
| Fourier versus directly assembled hopping Hamiltonian on a $4\times6$ torus | Entrywise error below $5\times10^{-14}$, Hermiticity below $2\times10^{-15}$, projector residual below $5\times10^{-15}$, trace within $10^{-12}$ of 24 |
| Pure-parent CMI versus MI using independent restrictions | Difference below $2\times10^{-12}$; also checked product and maximally mixed entropy |
| Four-mode Fock density, full block determinant and low-rank determinant | Noncommuting rotated probes, positive/negative times, and reduced Slater states agree within $1.23\times10^{-15}$; independent FFT/direct evaluation within $2.78\times10^{-16}$ |
| Independent Gaussian entropy, commutator and entropy derivative | Nonzero random-state $J=0.06198358337$ agrees with the Fock trace within $6.0\times10^{-16}$; derivative error falls from $5.62\times10^{-6}$ to $5.61\times10^{-10}$ as the step falls from $10^{-2}$ to $10^{-4}$ |
| Local marginal flow versus explicit Schatten norm | Checks $E^2$, equal-time and full-buffer zero, actual marginal generator, two- and four-factor contour inequalities |
| Purification, Hodge signs and static bound | Exact small-Fock identity includes a number-changing even observable on a disconnected exterior and validates the local doubled rotation |
| Operator-norm witness using a full-rank noisy state | Dense single-particle evolution agrees with momentum-space overlap and commutator norm within $10^{-13}$ |
| Long-buffer CMI | Cross-checks use ordinary entropy subtraction, independent particle/hole integrals, quadrature order, widths and parent sizes; raw values and estimated floors are preserved |

**High-precision stress test.** For $m=-1$, $16\times24$, $W=6$, we rebuilt the Bloch field, partial Fourier transform, covariance diagonalizations, and contour reference inverses with 60-decimal arithmetic. For each mode the two- or four-factor reference block was inverted directly; summing its contributions gives a determinant on insertion space. The smallest nondeterministic particle/hole distance in this reference was $1.51\times10^{-25}$. Deterministic modes at $k_y=0$ were assigned zero energy on detecting distances below $10^{-48}$. We compared two depths, $s=0,2,12,32$ and four corresponding separations, including wrap-sensitive points deliberately used only as precision tests. Maximum $G$ discrepancies relative to the reference were $1.49\times10^{-4}$, $2.19\times10^{-7}$ and $3.39\times10^{-7}$ for double-precision phase cutoffs $10^{-8},10^{-11},10^{-14}$. The smallest cutoff does not systematically improve the eigenvalues computed in double precision. At $s=2,y=-3$ the edge reference is 0.02156711038 and the $10^{-11}$ result is 0.02156717772. [60-decimal reference values](../data/high_precision.csv)

Across the main maps the largest imaginary residual is $5.93\times10^{-17}$. In the 11,520 main truncation rows the smallest raw $E^2$ is $-4.44\times10^{-16}$. The largest apparent excess of $E$ over a zero theorem bound is $2.11\times10^{-8}$, consistent with the square root of subtraction error at $s=0$. The raw diagnostics retain those points. The conditional-information floor is method dependent; a positive quadrature residual alone is insufficient evidence of a resolved tail. Systematic changes with grid, geometry, fit window and clipping are reported as sensitivities, without assigning sampling-based confidence intervals to deterministic calculations.

A clean execution of the full driver regenerated all 18 parameter settings from empty data and figures directories. Every array in 106 NPZ files matched exactly, as did the 835 dense static profiles, all disk commutators, all 11,664 truncation rows on the compared observables, and all numerical minimum depths. All 165 resolvent-tail CMI values agreed within $5.8\times10^{-15}$ nats. The largest change in an optimized finite-grid exponential upper bound was $3.94\times10^{-6}$. [Comparison of the two runs](reproduction_check.json)

All 14 quick tests passed. The same-size, radius-40 real-axis interlacing check on the width-44 cylinder gives $7.37160\times10^{-11}$ nats, within $7.4\times10^{-14}$ of the log-resolvent evaluation.

Run the complete quick suite with `python3 -m pytest -q` from the repository root. The separate reproduction driver runs the larger finite-size, quadrature, and arbitrary-precision checks. The tests for the orientation, static theorem, and purity use independent constructions; success of a test is a consistency check for the finite calculations and cannot prove a thermodynamic limit.

## Reproduction and open questions

The local repository contains the complete single-particle algorithms, fast Fock-space tests, raw arrays, finite-grid summaries, reproducible region definitions, and plotting scripts. From its root use the following commands in a Python environment with the dependencies installed.

```sh
python3 -m pip install -r requirements.txt
python3 -m pytest -q
python3 scripts/reproduce.py --analysis-only
python3 scripts/reproduce.py --full
```

The analysis-only command consumes the saved arrays. The full command recomputes the ground-state benchmarks, tail integrals, dynamics, noise controls, circuit witnesses and report tables. For the optional PDF step, install the versions in `requirements-report.txt` and run `python3 scripts/render_report.py`. The PDF uses the same canonical Markdown and local figures. The source audit records how to identify the supplied note; neither its PDF nor the downloaded papers are distributed. The [data manifest](../data/manifest.json) and [map index](../data/dynamics_manifest.csv) identify the source revision or file hashes, size grids, precision settings, and normalization conventions.

Three questions remain. First, does the noiseless half-plane one-site CMI ultimately decay exponentially, as a power, or on an intermediate scale? The observed curvature and the dependence on mass and anisotropy allow several answers. Second, can stationary-phase analysis of the exact regulated contour explain both the observed ridge velocity and its falling peak height? A uniform long-time estimate would decide the fate of arbitrarily small fixed thresholds. Third, how much of the finite-instance lower bound survives interactions? The rank-one Gaussian purification construction uses the structure of these states. Extending the entropic bounds with smaller constants or improving the general static correction would permit tests without an efficiently computable Gaussian covariance.

The study did not simulate an interacting model, a quantum block-encoding circuit, a second lattice Hamiltonian family, or the complete collection of approximate-A1 partitions in Yang's theorem. No continuum or thermodynamic extrapolation of a mixed-state topological invariant was performed. The long-time velocity fits used fixed thresholds of at least 0.005. The $L_y=8192$ extension covers selected times and one primary probe; the other phases, deformation and noise grid have shorter time windows. The largest CMI geometry was reserved for the baseline. Exact row-by-row parameter coverage is in the manifests.

## Sources and assumptions

The versions below were checked on 29 November 2026. The finite-time estimate is from the supplied unpublished research note. The static polarization and circuit inequalities in this report are deductions from the cited results.

- **Supplied research note, 25 September 2026, 14 pages.** *Conditional mutual information, modular commutators, and a state-weighted modular light cone*, SHA-256 `823d1eb9f58addcb4590bb909fa6795b101378bf1b1c496ca1488d9a75cb989a`. Lemma 1 (2.5) controls the right-weighted logarithmic Markov defect. Theorems 2 and 3, (2.7) and (2.12)–(2.14), give the commutator and marginal-flow bounds. Corollary 4 (2.15)–(2.18) requires an exponential CMI envelope on the actual regions. Lemma 7 (5.11)–(5.12) supplies the interpolation step. Section 7 (7.1)–(7.6) handles singular states and extends the observable estimate by continuity. To repeat the source audit, supply this file locally as `modular_markov_note.pdf` and the Lim–Kim PDF as `2508.16826v2.pdf`. Neither file is required to execute the numerics.

- **Lim and Kim, arXiv:2508.16826v2, 5 August 2026.** Theorem 1, (1)–(2), gives $\widetilde O(\kappa |s|\log\kappa\log(1/\epsilon))$ calls to a block encoding of the density matrix for operator-norm accuracy of observable flow, where $1/\kappa$ is the smallest positive *many-body* eigenvalue. Sec. II.C, (13)–(14), gives a different guarantee when acting on a prepared purification, with cutoff $\kappa=O(d^2/\delta^2)$ for vector error $\delta$ and subsystem dimension $d$. Sec. III.A, Fig. 1 and (15), describes entropy drift in a disk. Bounded finite-system entropy permits a local derivative test here. Sec. IV flags continuity of the modular commutator as a missing ingredient in their estimation argument. Yang later gives a finite-dimensional continuity bound in Thm. 3.2. Neither source supplies a lattice gate decomposition of an arbitrary density-encoding oracle. The local copy of Lim–Kim v2 had SHA-256 `8f9379e04eba99ea8d28552bb524084c3c298e8a7009ec7f4e68c2f7cff78207`. [Lim and Kim v2](https://arxiv.org/html/2508.16826v2)

- **Li, Firanko and Hsieh, arXiv:2605.00088v2, 30 October 2026.** Definition 1, (1)–(2), assumes exponential clustering of bounded operator correlations and CMI for contiguous cores, annular buffers and exteriors. Core-dependent prefactors may grow up to exponentially. For a fixed finite core, (4)–(6) relate ordinary correlations, trace distance and MI. Definition 2, (7), uses a recovery channel local to core plus buffer, universal over operations and Kraus decompositions, with exponentially small probability-averaged trace error and system-size-independent parameters. Theorems 1–2 give the two implications with their stated prefactor dependence. The approximate Theorem 9′ is indeed (66) in v2 and applies to general operators. Theorem 10 clusters a different multiplicative nonlinear correlator for two microscopic supports. Theorem 11 and Corollary 12 concern the canonical purification. Applying these statements to a reduced edge requires information about that reduced state. [Li, Firanko and Hsieh v2](https://arxiv.org/html/2605.00088v2)

- **Kim, Shi, Kato and Albert, arXiv:2110.06932v2 and 2110.10400v1.** The short work defines the oriented disk observable in (2), and the expanded work displays $J=\pi c_-/3$ in (3) for the Fig. 1 geometry. The regions exceed microscopic correlation lengths. The derivation relates an entanglement-based current to a chiral edge current under physical assumptions. The expanded work proves zero $J$ for an exact quantum Markov chain in (14). Its main-text description just before (16) and its Appendix A just after (66) print opposite signs for the ket flow generated by $K_{BC}$. Direct differentiation with this project's ket flow $e^{-isK_{AB}}$ and the entropy of $BC$ gives $+i\operatorname{Tr}\rho[K_{AB},K_{BC}]$. This order fixes the sign independently of the geometric orientation of a disk. [Short paper, v2](https://arxiv.org/pdf/2110.06932v2) · [Expanded paper, v1](https://arxiv.org/html/2110.10400v1)

- **Li, Lin, McGreevy and Shi, arXiv:2408.10306v3.** Theorem 3.1 excludes nonzero disk $J$ under exact bulk A1 for finite local dimension. Theorem 3.2 gives the charge analogue with onsite $U(1)$ symmetry. The auxiliary annular partitions in (2.2)–(2.3) and the adjacent disk sectors in (2.4) serve different purposes. Exponential decay to zero with finite buffer size does not impose exact A1. [Li et al. v3](https://arxiv.org/html/2408.10306v3)

- **T. H. Yang, arXiv:2609.09019v1.** In Fig. 1(b) the annular neighborhood of $C$ splits into $B,D$. With purifying complement $E$, (2.20), (2.23) express $\delta_1=S(BC)+S(CD)-S(B)-S(D)=I(C:E\mid B)$. For the response disk, (4.54) takes the largest defect among flow partitions $E|D|C$, $C'|M|D$ and auxiliary deformation partitions. Corollary 4.8, (4.104)–(4.106), uses the entropy range $R_{BC}=\min(S_{BC},\log d_{BC}-S_{BC})$ and $T^*=R_{BC}/|J|+1/\pi$. For regular two-dimensional partitions of scale $L$, fixed local dimension, polynomially many moves, and fixed $J=\pi c_-/3\ne0$, at least one defect obeys $\varepsilon^{(J)}_{\mathrm{A1}}\ge e^{-6R_{BC}/|c_-|}/P_J(L,|c_-|^{-1})$ with a positive polynomial $P_J$. An area-law budget $R_{BC}=O(L)$ therefore yields an inverse-polynomial times exponential lower bound on the *largest* defect. Our microscopic core and cylinder exterior do not implement this collection. [Yang v1, especially Sec. 4.7](https://arxiv.org/html/2609.09019v1)

- **Fan, arXiv:2206.02823v1.** The entropy derivative at zero modular time has an edge-mode interpretation in (12)–(13). Complete disks and annuli have different contact and orientation contributions. Figs. 2–4 test free systems, including a chiral superconductor. The regulated parity wave packets considered here probe another observable. **Gass and Levin, arXiv:2405.15892v1**, construct cluster-state-based examples with nonzero spurious $J$ at vanishing $c_-$ even at large size. Agreement in a QWZ state with its independent band invariant is a benchmark for that model. [Fan v1](https://arxiv.org/html/2206.02823v1) · [Gass and Levin v1](https://arxiv.org/html/2405.15892v1)

- **Haah, Hastings, Kothari and Low, arXiv:1801.03922v4.** Theorem 1 gives quasilinear spacetime gate count $O(nT\,{\mathrm{polylog}}(nT/\epsilon))$ and depth $O(T\,{\mathrm{polylog}}(nT/\epsilon))$ for bounded, geometrically local lattice evolution under its term-access and regularity assumptions. Theorem 2 is a worst-case gate lower bound. These require a specified local generator or hard Hamiltonian family. **Roberts and Swingle, arXiv:1603.09298v2**, compare a state-dependent butterfly velocity with the Lieb–Robinson upper speed, including free and strongly coupled examples. [HHKL v4](https://arxiv.org/html/1801.03922v4) · [Roberts and Swingle v2](https://arxiv.org/html/1603.09298v2)

- **Guo, Deshpande, Chu, Eldredge, Bienias, Devulapalli, Su, Childs and Gorshkov, arXiv:2007.00662v1.** The cited work is *Implementing a Fast Unbounded Quantum Fanout Gate Using Power-Law Interactions*. Its QFT operator-spreading lemma and ensuing theorem place normalized Frobenius weight on a distant qubit and use a Hamiltonian light cone to obtain time $\Omega(r)$ for finite-range or exponentially decaying interactions. Its finite-precision argument at (8)–(10) bounds observable error using the operator norm of the simulated unitary error. The present thermal-contour signal requires the additional static term derived above. [Guo et al. v1](https://arxiv.org/html/2007.00662v1)

### Earlier work on the numerical observables

Peschel derived the free-fermion marginal from the restricted two-point function. Klich's trace identity gives determinants of products of Gaussian operators. Fukui, Hatsugai and Suzuki give a gauge-invariant plaquette discretization of the Chern number. Fidkowski proves the spectral correspondence with the *flattened* physical edge Hamiltonian, which constrains edge crossings without fixing their modular group velocity. [Peschel](https://arxiv.org/abs/cond-mat/0212631) · [Klich](https://arxiv.org/abs/cond-mat/0209642) · [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172) · [Fidkowski](https://arxiv.org/abs/0909.2654)

The equal-quarter thermal contour occurs in Maldacena, Shenker and Stanford. Their controlled chaos-growth regime requires extra physical assumptions. Lin and Motrunich show a receding signal after passage of a free-fermion-local probe's front in an integrable Ising model. Zang derives chiral responses of Rényi entanglement and charge observables under modular flow. None of these results identifies a quantized directional parity-OTOC speed. [Maldacena, Shenker and Stanford](https://arxiv.org/abs/1503.01409) · [Lin and Motrunich](https://arxiv.org/abs/1801.01636) · [Zang](https://arxiv.org/abs/2603.09717)

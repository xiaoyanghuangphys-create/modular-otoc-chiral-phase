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

### Uniform static clustering for a rank-one parity target

There is a second route to the static correction that applies directly to the measured parity. It yields a vanishing tail even if the edge CMI has a long tail. The later depth calculation evaluates the underlying finite-matrix overlap, giving smaller constants than the general existence bound derived here.

Let $B=\Gamma(I-2|u\rangle\langle u|)$ for a normalized orbital supported on the microscopic target $T$. Put $Y=\rho^{1/2}$ and $Z=\rho^{1/4}B\rho^{1/4}$. Hilbert–Schmidt vectorization sends $M$ to $|M\rangle\rangle=\sum_{ij}M_{ij}|i\rangle|j\rangle$. Its quadratic form on $X\otimes X^{\mathsf T}$ gives $\operatorname{Tr}M^\dagger XMX$. Consequently $G$ equals $Q_B=\|Z\|_2^2$ times the difference of the expectations of this contraction in the normalized vectors $Z/\sqrt{Q_B}$ and $Y$. If $Q_B=0$ the signal vanishes.

Order physical orbitals before auxiliary orbitals and apply a Hodge unitary on the auxiliary copy. It sends an occupation subset $J$ to its complement times the sign of the permutation $(J,J^c)$. Expanding all minors then maps $|\Gamma(M)\rangle\rangle$ to the Slater determinant of the columns of $\binom{M}{I}$. This change of representation preserves every even exterior operator's support. In a real occupation basis transposition exchanges annihilation and creation and reverses each monomial's order. Occupation complementation on the right sends $c_j$ to $(-1)^{j-1}c_j^\dagger$. The remaining Hodge sign comprises onsite phases and the degree-dependent factor $(-1)^{k(k-1)/2}=i^k f(k\bmod 2)$, where $k$ is particle number, $f(0)=1$ and $f(1)=-i$. The parity-only phase commutes with an even observable, including one that changes particle number by two. This establishes locality on both copies for the full class of simulated observables.

In one-particle space let $a=\sqrt C$, $b=\sqrt{I-C}$, $\nu=\langle u|ab|u\rangle$, $\alpha=1-2\langle u|C|u\rangle$. The occupied isometry of $Y$ is $\binom{a}{b}$. For $\nu>0$ let $w=(ab)^{1/2}u/\sqrt\nu$. Multiplication by the target reflection in the graph of $Z$ changes just the plane generated by the orthonormal vectors $l=(aw,bw)$ and $v=(bw,-aw)$. For faithful $C$, multiply the graph $\binom{(a/b)^{1/2}(I-2uu^\dagger)(a/b)^{1/2}}{I}$ by $b$ on the right. Its columns on $w^\perp$ coincide with those of $Y$. Its remaining column, modulo those common columns, has components $\alpha$ and $-2\nu$ along $l$ and $v$. This gives $Q_B=\alpha^2+4\nu^2$ and, up to global phase, a Slater rotation with generator $J_0=|l\rangle\langle v|-|v\rangle\langle l|$ and angle $\theta=\arg(\alpha+2i\nu)\bmod\pi$ chosen in $[-\pi/2,\pi/2]$. The formula extends to singular occupations by continuity. At $\nu=0$ the weighted vectors are proportional or $Z$ vanishes, so the tail is zero.

For an exterior gap $g$, let $P$ project both copies onto sites with distance strictly less than $g$ from $T$. The unitary generated by $d\Gamma(PJ_0P)$ commutes with any even exterior observable. For $t_l=\|(I-P)l\|$, $t_v=\|(I-P)v\|$, the one-particle trace norm satisfies $\|J_0-PJ_0P\|_1\le2(t_l+t_v)$ by telescoping the two rank-one terms. The Fock-space operator norm of the difference of the generators is bounded by the same trace norm, by diagonalizing the Hermitian generator times $i$. Duhamel's formula and the pure-state trace-distance bound then give
$$
 |G(X,B)|\le4Q_B |\theta|(t_l+t_v).
$$
A separate evaluated overlap of the two Slater determinants gives $2Q_B\sqrt{1-|\langle Z/\sqrt{Q_B}|U_{\mathrm{inner}}|Y\rangle|^2}$ and one may use the smaller bound. The inner unitary is an explicit admissible choice. Its optimality is unnecessary.

For uniform decay, the unnormalized entries of $l$ and $v$ involve just $f_1(C)u$ and $f_2(C)u$, with $f_1(t)=t^{3/4}(1-t)^{1/4}$ and $f_2(t)=t^{1/4}(1-t)^{3/4}$. The normalization cannot cause an unbounded prefactor. Indeed $Q_B|\theta|/\sqrt\nu\le\pi\sqrt{Q_B\nu}$ by $\sin|\theta|=2\nu/\sqrt{Q_B}$. Both scalar functions are continuous on $[0,1]$, including the pure spectral endpoints. Polynomials uniformly approximate them, and every fixed polynomial of the exponentially decaying covariance has a size-independent spatial tail.

For an explicit rate, the degree-$n$ Bernstein polynomial of either function has uniform error at most $2(4n)^{-1/8}$, by its $1/4$-Hölder modulus and the variance of a binomial sample mean. Its weighted row and column sums are at most $(1+2K)^n$ using the kernel bound above for $C$ and $I-C$. Each polynomial's operator norm from $T$ to sites at distance at least $g$ is therefore at most $(1+2K)^n e^{-\mu g}$. For sufficiently large $g$, choose $n=\lfloor\mu g/[2\log(1+2K)]\rfloor$. This proves a dimension-independent static envelope of order $g^{-1/8}+e^{-\mu g/2}$ for a rank-one target and arbitrary even exterior contractions. This exponent is a conservative bound. At fixed noise $p>0$, $\|I-2C\|\le1-p$. The functions $f_j((1-z)/2)$ are analytic on $|z|<1$ and their Taylor approximants have exponentially small remainder on $|z|\le1-p$. Their weighted kernel constants grow at most exponentially in the polynomial degree by Cauchy's coefficient estimate on any intermediate circle. Taking degree a sufficiently small constant times $g$ yields exponential static clustering in this case.

### Check of the long-time depth witness

For the $m=-1$, $p=0$ strip with $(L_x,L_y,W)=(32,4096,10)$ at $s=128$ and $y=-135$, the stored absolute signal is $0.01076992700$. The phase guard is $0.00051724529$, the added signal precision margin is $10^{-8}$, and the uniform target-specific correction at gap eight is $0.00055559601$. Subtracting all three and $8\epsilon$ with $\epsilon=0.001$ leaves $0.00169708$. For every range-one circuit of depth at most 127 the support has gap at least eight, giving a contradiction with this positive margin. The conclusion $D\ge128$ applies to ordinary full-space accuracy for each extension of the exact support logarithm.

The phase guard can be checked without estimating the logarithms of tiny eigenvalues. For a normalized probe vector $u$ with covariance occupations $\lambda_j$, put $w_j=|u_j|^2\sqrt{\lambda_j(1-\lambda_j)}$ and $w=\sum_jw_j$. If $u'$ and $u''$ differ by phases $\Delta\phi_j$, Wick expansion for rank-one parities gives $E^2=8[w^2-|\sum_jw_j e^{i\Delta\phi_j}|^2]$. For arbitrary phases on capped modes, the inner modulus is at least $\max(0,w-2\sum_{\mathrm{capped}}w_j)$. The change in $F$ is then at most $2E$. Both phase evolutions commute with the state, so $Q$ is invariant and this also bounds the change in $G$. Exactly deterministic modes have $w_j=0$. The guard controls phase truncation for the covariance supplied to the calculation. Finite-precision construction of that covariance is checked separately.

An independent calculation used the occupied **and empty** Bloch spinors at each $k_y$. For each band the $20\times32$ factor consists of the spinor components times $e^{ik_x j}/\sqrt{32}$ for $j=0,\ldots,9$. The squared singular values of the occupied factor give small $\lambda$ directly, and those of the empty factor give small $1-\lambda$ directly. Left singular vectors were used for $\lambda<1/4$ and $\lambda>3/4$, respectively, with a Hermitian eigensolve in the middle. Computing the contour at the single specified pair gave $|G|=0.01076992829$ at cutoff $10^{-11}$ and $0.01076959862$ at $10^{-29}$, where the phase guard was $6.29\times10^{-10}$. A QR-based overlap using the two independently resolved probabilities gave $\chi(8)=0.00055558171$. These numerical differences are small compared with the positive exclusion margin. This check uses double precision and supplies no machine-verified interval enclosure.

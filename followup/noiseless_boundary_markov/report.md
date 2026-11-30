# Does a noiseless Chern-insulator boundary have finite Markov length?

**Straight entanglement cuts in the two-orbital Qi–Wu–Zhang model**

Research report · 29 November 2026 · entropies in nats

## Findings

**Yes at fixed width. Two half-plane representatives have infinite length, and the generic case is open.** In the isotropic Chern phase, every mass $-2<m<-1$ has exponential mutual information (MI) and conditional mutual information (CMI) on each fixed-width strip, with a common length for all finite cores on that strip. The proof gives system-size-independent tangential bounds and explicit width dependence. It does not bound the lengths as the width grows. At $m=-1.5$ the matched data are consistent with a width-independent length. Existence of even one noiseless chiral representative with a uniform two-dimensional length remains open.

**A negative result holds in the actual half-plane.** At $m=-1$ and $m=-0.5$, one site on the boundary suffices to rule out every exponential CMI envelope, both in the half-plane and on infinite strips of width at least two. An isolated momentum with a deterministic covariance cluster carrying boundary weight forces a nonanalytic local spectral function. Exponential CMI would make it analytic. The same argument excludes decay faster than every inverse power. A width-one strip, an atomic product state and an endpoint carried away from the core illustrate why the hypotheses matter. The result distinguishes models with the same Chern number. It does not determine the exact power of the observed decay.

**Matched numbers.** At width 64 on the same $192\times240$ parent and buffer radius 40, the CMI is $7.35\times10^{-11}$ for $m=-1$ and $1.65\times10^{-8}$ for $m=-0.5$. For $m=-1.5$, direct resolvent subtraction is below its numerical resolution. An independent evaluation of an upper bound gives $7.69\times10^{-13}$ there and $7.69\times10^{-13}$ on a $256\times336$ parent after rounding. Independent lower bounds for the two exceptional masses are $5.11\times10^{-12}$ and $1.57\times10^{-9}$. These evaluations distinguish the models even after the generic direct estimate loses precision. The inequalities are analytic. Their reported numerical evaluations use doubles and quadrature. They bound finite tori, with finite-size variation measured separately.

**Chirality survives rapid decay on the measured window.** The $m=-1.5$ candidate has Chern number $+1$, disk modular commutator $1.04719754$ at radius 12 and $1.04719755$ at radius 15, close to $\pi/3$. Its regulated parity signal at modular time 12 peaks 12 sites along the negative boundary direction. Reflecting the Hamiltonian or measuring on the opposite cut reverses the direction. By time 768 the peak has propagated to $y=-700$ and fallen to about $0.00408$. A late ridge and a crossing of a fixed signal threshold answer different questions.

## Model, partitions and limit order

With lattice spacing one and a periodic pure lower-band-filled parent, we use
$$
 H(k)=a_x\sin k_x\,\sigma_x+\tau\sin k_y\,\sigma_y+(m+\cos k_x+\cos k_y)\sigma_z,\qquad
 P_-(k)=\tfrac12(I-H(k)/|d(k)|).
$$
The covariance convention is $C_{ij}=\langle c_j^\dagger c_i\rangle$. Restrict rows and columns of the Fourier transform of $P_-$ to obtain the actual marginal. Each physical site has two complex orbitals and Hilbert dimension four. Observables are parity even. Unless specified $a_x=\tau=1$ and no noise is applied. The sign of the Chern number uses the occupied plaquette convention in the code. All primary negative masses have Chern number $+1$. Reflection changes its sign. The positive-mass controls and atomic projector have Chern number zero.

The direct gaps for $m=-1.8,-1.5,-1.2,-1,-0.5$ are respectively $0.4,1,1.6,2,1$. The controls $2.2,2.5,2.8,3$ match the first four gaps. The model table also records the fine scan across $-1$, two anisotropies for each of $-1,-1.5$, three reflections, and the product state $H=\sigma_z$. Minimizing $|d|^2$ over $\cos k_y$ takes its minimum at an endpoint since the expression is affine there. Minimize the resulting quadratic on $[-1,1]$ in $\cos k_x$. This exact gap and the independent $100^2$ mesh check resolve, for example, the slightly off-grid minimum $0.999608$ at $m=-1.5,a_x=0.7$. [Gap and Chern inventory](data/models.csv)

Let $A$ be the marked core, $X=AB_\ell$ its intrinsic graph ball of radius $\ell$ in the retained domain $R$, and $C=R\setminus X$ its **entire** exterior. Measure $M_\ell=I(A:C)$ and $\eta_\ell=I(A:C\mid B_\ell)$. The default core is one edge site. At fixed strip width $W$ we first take the transverse parent and tangential circumference large, allowing $\ell$ eventually to span the strip. For the half-plane the exterior is exhausted at each fixed $\ell$, with $W>\ell+\mathrm{depth}$ and room in both periodic directions, before $\ell$ increases. With one common parent and identical $X$, adding exterior sites increases CMI by the chain rule. Changing the periodized parent also changes its local covariance. An observed small size change does not upper-bound the infinite-exterior remainder. The pure-parent partition has a complete shield. A disk with boundary core probes curvature and lattice placement. The adjacent-sector disk used for the modular commutator is described separately.

![Lattice partitions in normal and tangential coordinates. The fixed strip eventually has a buffer reaching its far cut. The wide-strip calculation retains an exterior beyond the buffer in both directions.](figures/partition_geometries.png)

## What existing results imply for a cut

The thermodynamic statement studied here fixes a finite core, sends the retained exterior to infinity at fixed buffer, then increases the buffer. The original torus state is pure. Its strip and disk marginals are generally mixed. The hypotheses below distinguish these three states and the families of partitions used to test them. The public papers and the supplied September research note were accessible for the source check on 29 November 2026.

**Local stability.** Li, Firanko and Hsieh, *A unified framework for locally stable phases* (v2), Definition 1, Eqs. (1)–(2), require exponential connected-operator clustering and exponential CMI across annular shields. The lengths are independent of system size. The core prefactors may grow up to exponentially in core size. Eqs. (3)–(6) compare operator correlations, trace norm and MI for microscopic cores. Definition 2 and Theorems 1–2 relate these hypotheses to recovery of a local operation by a local channel, with the stated dimension and core-size factors. The fixed-width proof below gives the entropic hypotheses with a linear mode-count prefactor. Here the local algebras and operational interpretation use even observables and parity-preserving fermionic operations. Extending a spin-system recovery theorem to a specified graded-algebra channel model needs that identification. Their Theorem 9′, Eq. (66), concerns approximate computation of nonlinear observables under assumptions on the state whose modular flow is used. [Li–Firanko–Hsieh v2](https://arxiv.org/html/2605.00088v2)

**Pure parents and general Gaussian bounds.** Yi et al., *Universal decay of mutual information and conditional mutual information in gapped pure- and mixed-state quantum matter* (v3), Theorem 1, Eqs. (3)–(4), preserve superpolynomial decay along an almost-local gapped phase when the initial ground states have that property. Their Fig. 1 partitions a closed system into a contractible core, a complete shield and its exterior. Tracing out degrees of freedom from the shield changes that hypothesis. Negari et al., *Approximation theorems for fermionic Gaussian states* (v1), Definition V.1 and Theorem V.2, Eq. (124), derive a bound proportional to inverse separation for translates of two fixed finite reference regions under exponential MI clustering, uniformly in the finite buffer. The constant depends on both reference shapes. This leaves an exponential estimate with an unbounded exterior open. [Yi et al. v3](https://arxiv.org/html/2510.22867v3) · [Negari et al. v1](https://arxiv.org/html/2610.01860v1)

**Endpoint singularities.** Newsom and Levin, *An Instability of the Quantum Markov Length* (v1), give an arbitrarily weak depth-two Gaussian channel acting on a one-dimensional vacuum. Its fine-tuned dark mode yields a quadratic zero, Eq. (13). The entropy of an interval of length $N$ has a correction proportional to $-N^{-2}$, Eq. (15) and Appendix E. Combining four such terms gives Eq. (16) for large adjacent intervals. Varying the relative channel weights, or changing the input to a suitable mixed state, lifts the zero and restores exponential corrections in that example (Appendix F). The mechanism suggests looking for a nonanalytic boundary spectral function. The half-plane proof here needs an additional implication from CMI for a fixed microscopic site to Fourier decay of that site's spectral function. Their interval exponent does not transfer. [Newsom–Levin v1](https://arxiv.org/html/2610.12929v1)

**Exact and approximate bootstrap.** Shi, Kato and Kim's *Fusion rules from entanglement* (v3), Eqs. (3)–(4), impose exact A0 and A1 entropy identities on prescribed elementary disk configurations. In A1 the defect is $S(BC)+S(CD)-S(B)-S(D)$. Li, Lin, McGreevy and Shi's *Strict area law entanglement versus chirality* (v3), Theorem 3.1, forces the disk commutator to vanish under exact bulk A1 in finite local dimension. Yang, *Modular commutator as a robust topological invariant and approximate Markovianity* (v1), Eqs. (2.20), (2.23), expresses the A1 defect as CMI with a purifying complement. His Corollary 4.8, Eqs. (4.104)–(4.106), lower-bounds the **maximum** defect over the response and auxiliary deformation partitions when the disk has nonzero $J$. For regular scale-$L$ partitions it is at least $\exp[-6R_{BC}/|c_-|]$ divided by a polynomial in $L,|c_-|^{-1}$, with $R_{BC}=\min(S_{BC},\log d_{BC}-S_{BC})$. Even an area-law entropy budget allows a defect exponentially small in a linear size. The one-site half-diamond never samples this full family. Liu and van Luijk (v2), *An entropic characterization of Haag duality*, relate asymptotic vanishing of a split-annulus CMI to Haag duality for commuting factors generated by increasing finite matrix algebras. This equivalence supplies no exponential rate for the reduced edge studied here. [Shi–Kato–Kim v3](https://arxiv.org/html/1906.09376v3) · [Li et al. v3](https://arxiv.org/html/2408.10306v3) · [Yang v1](https://arxiv.org/html/2609.09019v1) · [Liu–van Luijk v2](https://arxiv.org/html/2609.13550v2)

**Entanglement edge and modular response.** Fidkowski (v4) connects the free-fermion entanglement spectrum to the flattened physical edge Hamiltonian. Qi, Katsura and Ludwig (v1) obtain an effective chiral CFT description by cutting and quenching a coupled edge. The protected crossing is near occupation one-half, spatially and spectrally distinct from the deterministic endpoints tested here. Kim, Shi, Kato and Albert's short (v2) and expanded (v1) papers define the oriented three-sector disk observable and relate it to $\pi c_-/3$ under their bulk and edge assumptions. Fan (v1), Eqs. (12)–(13), relates the modular entropy response to edge transport. These results motivate three independent measurements here: Chern sign, disk response and a directed regulated parity wave packet. Only the first two are compared to a quantized value. [Fidkowski v4](https://arxiv.org/abs/0909.2654v4) · [Qi–Katsura–Ludwig v1](https://arxiv.org/abs/1103.5437v1) · [Kim et al. short](https://arxiv.org/pdf/2110.06932v2) · [Kim et al. expanded](https://arxiv.org/html/2110.10400v1) · [Fan v1](https://arxiv.org/html/2206.02823v1)

**Local modular estimates and simulation.** The supplied unpublished note, *Conditional mutual information, modular commutators, and a state-weighted modular light cone* (25 September 2026), gives the right-weighted defect bound in Lemma 1 (2.5), the commutator estimate in Theorem 2 (2.7) and the actual subregion modular-flow estimate in Theorem 3 (2.12)–(2.14). Corollary 4 requires the exponential CMI envelope for the same regions. For $d=\min(d_A,d_C)$ the note uses $q_d(\eta)=\sqrt{\eta}\,[2+\sqrt{2\log(4d/\eta)}]$ and the factor $\sinh(\pi|s|)/\pi$ for finite time. The faithful-state ordered surrogate is $\rho_{BC}^{is}\rho_B^{-is}\rho_{AB}^{is}$. The exterior factors commute with an even core observable and cancel in its conjugation. Section 7 takes logarithms on support, with the observable estimate extended by continuity for singular states. One may set the logarithmic generator to zero on the kernel for the weighted quantities. Changing a positive occupation requires a separate error check. The dynamical section checks the finite-instance bound with the actual marginal. Lim and Kim, *A quantum algorithm for modular flow* (v2), Theorem 1 and Sec. II.C, instead count calls to a density block encoding, with different guarantees for operator accuracy and action on a supplied purification. No global-unitary circuit complexity follows from a spatially localized approximation to one observable. The note's SHA-256 fingerprint and the prior full source audit are archived with the baseline. [Lim–Kim v2](https://arxiv.org/html/2508.16826v2) · [Baseline source audit](../../report/sources.md)

## Endpoint classification and exponential bounds at fixed width

Let $P$ be the lower-band projector of the gapped two-orbital parent. After Fourier transformation along the cut, $C_W(k)=Q_WP(k)Q_W|_{Q_W}$, where $Q_W$ retains $W$ consecutive transverse cells. Write $z=e^{-ik_x}$, $a=m+\cos k$, $b=-\tau\sin k$, $U=(1+a_x)/2$, and $V=(1-a_x)/2$. In the ordered $\sigma_y$ basis with eigenvalues $(-1,+1)$ the diagonal entries of $H$ are $b,-b$, and its lower and upper off-diagonals are $v(z)=Uz+a+Vz^{-1}$ and $v(z^{-1})$. We assume $a_x>0$, $|\tau|=1$.

**Theorem.** For any fixed $W\ge1$, the isotropic model with $-2<m<-1$ has a positive continuum occupation margin $\delta_W$ uniform in $k$. The same holds for all the isotropic trivial masses studied here and for both $a_x=1.1$ deformations. For $W\ge2$ there is an exact zero and an exact one precisely on the rational-energy slices below. Each has multiplicity $W-1$. Every non-atomic $W=1$ case has a positive margin. Here “zero” and “one” describe a tangential momentum **fiber**. A singleton momentum has zero measure in the infinite tangential direction, even though neighboring momenta can be arbitrarily close to deterministic.

**Necessity.** Equality in the projector quadratic form at either endpoint makes the zero extension of a strip vector a full-line eigenvector of $P$. Its two components are polynomials of degree at most $W-1$ in $z$. On the circle, $Hv=sEv$, where $s=+1$ is the null sector of $C_W$ and $s=-1$ is the null sector of $I-C_W$. Taking a nonzero component forces $E$ to be rational. In the isotropic case
$$
 E^2=1+b^2+a^2+a(z+z^{-1}).
$$
The simple pole at zero for $a\ne0$ excludes a rational square. Thus an endpoint requires $a=0$, i.e. $k=\pm\arccos(-m)$ when physical. At $m=-1$ the two roots coincide. For $m<-1$ there are none. The projector is continuous on the compact momentum torus, so the continuous lowest particle and hole eigenvalues have a strictly positive minimum when there is no endpoint.

For $a_x\ne1$, put $c=(z+z^{-1})/2$. The squared energy is
$$
 E^2=(1-a_x^2)c^2+2ac+a^2+b^2+a_x^2.
$$
A rational square root can have poles of at most first order only at zero and infinity. Since the physical square root is positive and reciprocal on the circle, it must be $e+\kappa c$ with real $e>|\kappa|$. Matching coefficients proves impossibility for $a_x>1$. For $0<a_x<1$ the necessary and sufficient condition is
$$
 a_x^2 a^2=(1-a_x^2)(b^2+a_x^2),\qquad
 \kappa=\operatorname{sgn}(a)\sqrt{1-a_x^2},\quad e=a/\kappa .
$$
The gapped-circle condition ensures $e>|\kappa|$. Candidate values
$$
 \cos k=-a_x^2 m\ \pm\sqrt{(1-a_x^2)(1+a_x^2-a_x^2m^2)}
$$
must be real and lie in $[-1,1]$. These exceptional slices generally have a **dispersive** transverse energy. Lowering $a_x$ to 0.7 creates exact endpoints at $m=-1.5$, while raising it to 1.1 removes them at $m=-1$. The gapped parent retains its Chern number.

**Sufficiency and multiplicities.** At $a=0,a_x=1$, the two-cell vector $(sE+b,z)^T$ belongs to the $s$ band. Its $W-1$ translates are orthogonal, and the two remaining boundary orbitals have occupations $(1\pm b/E)/2$. For a nonflat rational slice, start from
$$
    \binom{z(sE+b)}{Uz^2+az+V}.
$$
The first polynomial has reciprocal roots. At a root, $v(z)v(z^{-1})=(E-b)(E+b)=0$. When the roots are distinct, reciprocity puts one in the second polynomial and one in its reverse. They cannot both belong to the second polynomial, since its root product $V/U\ne1$. At a repeated root $z=\pm1$, the second polynomial has a simple zero there since $U-V=a_x>0$. Cancel the common linear factor. The primitive vector has degree one and nonzero coefficients at its first and last cells. All polynomial band vectors are polynomial multiples of it, by coprimality of the two components and the one-dimensional eigenspace over the rational-function field. The flat-slice primitive gives the same conclusion directly. Hence there are exactly $W-1$ independent translates per endpoint. In particular a one-cell strip has none. The atomic product state is distinct, with $W$ zeros and $W$ ones for every momentum and identically zero MI and CMI.

The primitive vector starting at cell zero touches the microscopic boundary core; $W-2$ other translates can be chosen strictly away from it. On flat slices these translates are already orthogonal. On dispersive rational slices use the projector onto the degenerate sector for invariant core weights. The boundary weights below are for the single normalized primitive starting at zero and give rigorous positive lower bounds to the total endpoint weights. The first sign labels the null sector of $C_W$. Changing the sign of $k$ interchanges the two weights.

| $m$ | $a_x$ | nonnegative $k_*$ | $s=+$ boundary weight | $s=-$ boundary weight |
|---:|---:|---:|---:|---:|
| −1 | 1 | 0 | 0.50000 | 0.50000 |
| −0.5 | 1 | 1.047198 | 0.17267 | 0.82733 |
| −1.5 | 0.7 | 1.276100 | 0.09645 | 0.90355 |
| −1 | 0.7 | 1.796860 | 0.09390 | 0.90610 |

**Finite transverse parents.** Discrete circle samples alone do not imply a polynomial identity. For the untwisted or twisted regular transverse mesh, multiply $((Hv)_j)^2-E^2v_j^2$ by $z^2$; its degree is at most $2W+2$. More than $2W+2$ distinct samples therefore enforce the identity. This excludes spurious exact endpoints on all generic fibers at these sizes. At a rational slice the equation with the physical rational $E$ can itself be cleared of a pole, so its primitive solutions persist with the continuum multiplicity for such sizes. Moreover, the gapped projector extends analytically to a uniform complex strip in $k_x$. Periodization of each Fourier coefficient converges exponentially in $L_x-W$, uniformly in $k$; the $2W\times2W$ matrix converges in operator norm at each fixed $W$. The strictly positive continuum margin thus gives a margin at least $\delta_W/2$ for all sufficiently large $L_x$. The finitely many remaining integer $L_x>2W+2$ also have a positive minimum by compactness in the generic case. An arbitrarily long, possibly twisted, tangential cylinder only samples these bounds. Avoiding a rational $k_*$ with a tangential twist yields a finite-mesh gap that closes when the tangential spacing tends to zero.

### A fixed-width bound for arbitrary cores

Let $Q=I-2C_R$ on a whole fixed-width strip or a restriction of it, with $q=1-2\delta_W<1$. Take a small $\mu>0$ inside the projector's exponential locality rate and let $K\ge1$ bound the row sums of $|Q_{ij}|e^{\mu d(i,j)}$ on the strip. Here the distance is the intrinsic distance of the full strip, periodically minimized on a cylinder. The parent gap bounds $K$ uniformly in tangential size, including large finite transverse parents as above. Use their common positive margin in defining $q$ when comparing such sizes. Any principal submatrix $Q_X$ has norm at most $q$. For a finite compression,
$$
 S(X)=|X|_{\mathrm{orb}}\log2-\sum_{n\ge2,\ n\ {\mathrm{even}}}
             \frac{\operatorname{tr}Q_X^n}{n(n-1)}.
$$
For CMI combine the four traces on $ABC,AB,BC,B$. A closed walk contributes only if it visits both $A$ and $C$. Its path length is at least $2g$, where $g=d(A,C)$. Mark one visit to $A$ and overcount at most $n$ rotations. For $r_A$ one-particle orbitals in $A$, the absolute combined trace is at most $n r_A K^n e^{-2\mu g}$. For long walks compare each compression with the same compression zeroed on $A$. Their difference has rank at most $2r_A$ and norm at most $2q$. A telescoping sum of powers bounds each trace difference by $4n r_A q^n$. There are two such differences. Taking $\alpha=\mu/(1+\log K)$, summing the spatial bound through $n=\lfloor\alpha g\rfloor$, and the norm bound thereafter yields, for $0<q<1$,
$$
 I(A:C\mid B)\ \le\ r_A
 \left(\frac{2\alpha}{e\mu}+\frac{8}{1-q}\right)
 e^{-\min(\mu/2,\alpha|\log q|)g}.
$$
Indeed the first sum is at most $r_A\alpha g e^{-\mu g}$, and the second is bounded by the stated geometric series. If $q=0$ the covariance is a product. Putting $B=\varnothing$ gives MI. The estimate covers every core and buffer with the stated separation, including growing cores with a linear prefactor $r_A=2|A|$. It survives the infinite tangential exhaustion. It establishes the entropic uniformity at fixed $W$; operational stability statements also require the hypotheses and notion of locality of the applicable recovery theorem. Both the derived length and its prefactor can deteriorate as $W$ grows.

### Deep bulk vectors and boundary obstructions

Choose a cell near the middle of a wide strip. The on-site orbital trace of either band projector at a fixed $k$ is one. For one of its two local basis vectors $u$, $w=Pu$ thus has norm at least $1/\sqrt2$. The gapped projector has a transverse exponentially decaying kernel, so $\|(1-Q_W)w\|\le C e^{-\gamma W/2}$ up to a constant reflecting the choice of central cell. As $(I-P)w=0$, the hole Rayleigh quotient on $Q_Ww$ is at most $\|(1-Q_W)w\|^2/\|Q_Ww\|^2$. Exchanging bands yields a corresponding particle bound. Hence $\delta_W\to0$ at least exponentially for these trivial and chiral models. A single projected local vector suffices; a complete localized basis is unnecessary. This bound concerns the global spectrum. The boundary-core resolvent can have strongly suppressed weight on such deep modes.

At a dispersive rational slice, the compressed projector on a transverse half-line has a spectrally isolated kernel as well. The rational full-line symbol has no unit-circle poles. Its one-sided Fourier tails are finite sums of polynomial multiples of geometric sequences, by partial fractions. Each associated Hankel matrix across a single cut has finite rank because its column shifts span a finite-dimensional space. Consequently $C-C^2=Q P(I-Q)P Q|_Q$ has finite rank, so there are only finitely many fractional eigenvalues. The compact null vector supplies nonzero boundary-core weight.

At nearby nonrational slices, the half-line fiber is injective in both sectors. A half-line-supported pure-band vector has Hardy $H^2$ components in $z$. Multiplying the squared component equation above by $z^2$ makes it an $H^1$ identity by uniqueness of its boundary values. Thus $E^2$ would have a meromorphic square root in the unit disk. In the isotropic case its simple pole at zero forbids this. In the anisotropic case its poles at zero and infinity are even. A nonsquare rational $E^2$ therefore has a zero of odd order, and reciprocity pairs it with its inverse. The parent gap excludes unit-circle zeros, so one such odd zero lies inside the disk. This excludes the Hardy vector. The half-plane and fixed-strip obstruction theorem in the accompanying section now applies to every isolated rational slice in the table, including the $a_x=0.7$ deformations. At generic parameters the half-plane case remains open.

### A quantitative two-cell asymptotic and CMI lower bound

At $W=2$ one can compute the leading coefficient of the isotropic contact. Write $D=\sqrt{1+b^2}$, $h=(D+b)^{-1}$. A spinor on two cells is $(u(z),v(z))$ with both polynomials of degree at most one. Its lower-band weight equals the integral of $|v-r u|^2/(1+|r|^2)$, where $r=(a+z)/(E+b)$. Divide by the spinor's total norm squared to obtain its Rayleigh quotient. At $a=0$ the unique null line is $(1,hz)$. The isolated eigenspace is analytic in $a$ at fixed $b$. Expand near this normalized line, temporarily fixing its gauge by $u(0)=1$.

At order $a$, the coefficient of $z^2$ in $r$ is $-h^2/(2D)$, so the coefficient of $z$ in the first correction to $u$ must be $h/(2D)$ to cancel it; the other first-order residuals can be canceled by $v$. At order $a^2$, the coefficients of $z^{-1}$ and $z^3$ in $ru$ are $-1/(8D^3)$ and $h^2/(8D^3)$, respectively. This follows by expanding $E=D+a(z+z^{-1})/(2D)+a^2[1/(2D)-(z+z^{-1})^2/(8D^3)]+O(a^3)$. The two coefficients are beyond the adjustment range of $v_2-hzu_2$, which spans modes $0,1,2$ and cancels all other residuals. The zeroth-order residual weight and inverse spinor normalization are both $(1+h^2)^{-1}$. Fourier orthogonality now gives
$$
 \lambda_{\min}(C_2)=K(b)a^4+O(a^5),\qquad
 K(b)=\frac{1+h^4}{64D^6(1+h^2)^2}
      =\frac{1+2b^2}{128(1+b^2)^4}.
$$
The expansion is locally uniform in $b$ by analyticity and the isolated null line. Transverse cell reflection composed with the spin antiunitary $i\sigma_y$ times complex conjugation preserves transverse momentum in a fiber, reverses the band sign, and preserves the strip; hence the particle and hole endpoint probabilities agree at each $k$. This symmetry swaps the two cuts. Substituting the physical $a(k),b(k)$ yields
$$
 m=-1:\quad \lambda_{\min}\sim q^8/2048,\qquad
 m=-0.5:\quad\lambda_{\min}\sim (45/38416)\,q^4,\quad q=k-k_* .
$$
At $q=0.003$ the 85-digit Fourier compression gives respectively $3.2035460\,10^{-24}$ and $9.4844623\,10^{-14}$. The predicted leading terms are $3.2036133\,10^{-24}$ and $9.4882\,10^{-14}$. Wider strips can have multiple rates within one endpoint cluster. At $W=4$ the particle minimum for $m=-1$ is $1.1913\,10^{-39}$ at $q=0.01$ and $5.1313\,10^{-48}$ at $q=0.003$; the ratio corresponds to a local exponent near 16. At $W=2$, $a_x=0.7$, the values at those two offsets near the positive rational root are $3.2029\,10^{-7},2.8801\,10^{-8}$ for $m=-1$ and $1.2918\,10^{-7},1.1633\,10^{-8}$ for $m=-1.5$, consistent with quadratic contact. At these last two dispersive rational slices the quadratic *order* can also be proved. The unique null line at $W=2$ has the primitive polynomial spinor $v_0(z)$ constructed above; its two components have no common root. If the analytic lowest occupation were $o(q^2)$, its analytic normalized strip eigenvector would have an expansion $v_0+qv_1+O(q^2)$ with polynomial $v_1$. Its wrong-band projection has norm $o(|q|)$, forcing the differentiated full-band equation
$$
   (H_0-sE_0)v_1=(s E_1-H_1)v_0,\qquad E_1=(\partial_k E^2)_0/(2E_0)
$$
as an identity on the circle and hence of rational functions. Let $\beta=1-a_x^2$ and $\Delta(k)=a_x^2a^2-\beta(b^2+a_x^2)$. At the complex zeros of $E_0=e+\kappa c$ one has $c=-a/\beta$ and $(\partial_k E^2)_0=-\Delta'(k_*)/\beta$. Both physical deformed roots listed in the table are simple zeros of $\Delta$. Thus $E_1$ has a genuine pole at a finite nonzero $z$, while $H_0,H_1,E_0$ and $v_1$ are regular there. The coprimality of $v_0$ precludes cancellation in both components. This contradicts the differentiated equation. Positivity and analyticity then force $\lambda_{\min}\sim c q^2$ with $c>0$.

For $W=2$ and either isotropic exceptional mass, the contact order $p$ yields a rigorous algebraic lower bound for the one-site whole-exterior CMI on the tangentially infinite strip. Define
$$
 F_t(k)=\operatorname{tr}_{A}\big[t(t+C_2(k))^{-1}\big],\qquad 0<t<1.
$$
At each isolated root the simple low mode scales as $|q|^p$, with strictly positive boundary weight; the other three eigenvalues stay uniformly positive in that neighborhood. Away from the finitely many roots the full covariance has a positive lower bound. Integrating with normalized momentum measure therefore gives $\int F_t\le C t^{1/p}$ by the change of variables $q=t^{1/p}u$, and $\int F_t^2\ge c t^{1/p}$ by restricting to $|q|<t^{1/p}$. Since $F_t\ge0$, every Fourier coefficient is bounded in magnitude by $\int F_t$. Parseval implies
$$
 \sum_{|y|>\ell}|\widehat F_t(y)|^2
 \ \ge c t^{1/p}-(2\ell+1)C^2 t^{2/p}
 \ \ge (c/2)t^{1/p}
$$
for $0<t<c_1(2\ell+1)^{-p}$. The Schur inequality for the bare resolvent in the obstruction section bounds the particle integrand below by $t^2\|[(t+C_R)^{-1}]_{A,C_\ell}\|_{\mathrm{HS}}^2$. The same-edge sites with $|y|>\ell$ lie in that exterior, and the squared norm of each two-orbital block dominates half its squared trace. The inequality passes to infinite volume by strong resolvent convergence on finite target lists and Fatou's lemma, followed by exhaustion. Integrating over this small-$t$ interval proves
$$
 \eta_\ell(R_2)\ \ge c_2(2\ell+1)^{-(p+1)} .
$$
Thus an exponential CMI upper bound fails at this width even when the exact momentum occupies zero continuum measure. The powers 9 at $m=-1$ and 5 at $m=-0.5$ specify lower bounds. The same argument at the two simple $a_x=0.7$ roots gives the lower-bound power 3 for each of the deformed models at $W=2$.

For any fixed finite $W\ge2$ in this family there is also a finite-power lower bound at isolated rational slices, with exponent depending on the local branches. Real analytic Hermitian perturbation theory in one parameter gives local analytic eigenvalues and normalized eigenvectors (Rellich branches). For each branch reaching zero write $\lambda_j(q)\asymp |q|^{p_j}$ and its core weight $w_j(q)\asymp |q|^{2d_j}$, excluding weights identically zero. Positivity and punctured injectivity give finite even $p_j\ge2$, while $d_j$ is a nonnegative integer. Select a branch at any root minimizing $\alpha=(2d_j+1)/p_j$ *over all roots and contributing branches*, and denote its indices by $p,d$. A nonzero total core weight at a root ensures $\alpha\le1/2$. Integrating each branch of $F_t$ as above gives $\int F_t=O(t^\alpha)$; other branches with exponent ratio equal to one contribute at most $O(t\log(1/t))$. Restrict the selected branch to $t^{1/p}/2<|q|<t^{1/p}$ to obtain $\int F_t^2\ge c t^{(4d+1)/p}$. Since $2\alpha-(4d+1)/p=1/p$, the same Fourier-tail subtraction works for $t\le c_1(2\ell+1)^{-p}$, giving
$$
    \eta_\ell(R_W)\ \ge\ c_W(2\ell+1)^{-(p+4d+1)} .
$$
This statement excludes stretched exponentials as well as exponentials at each such finite width. Establishing a leading CMI exponent or a width-uniform coefficient requires additional information.

The half-plane obstruction also excludes every super-algebraic upper bound, including any stretched exponential, through its own infinite-dimensional argument. There the singular part of the core trace behaves between positive multiples of $|q|^{2r}\log(1/|q|)$ for some finite integer $r\ge1$. Such a function cannot be $C^{2r}$ at zero, by Taylor's theorem. On the other hand, the same-edge Fourier trace in the obstruction section satisfies $\sum_{|y|>\ell}|\widehat F(y)|^2\le 2\eta_\ell$. If $\eta_\ell=O(\ell^{-s})$ for $s>4r+1$, summing $|y|^{2r}|\widehat F(y)|$ over dyadic shells and applying Cauchy–Schwarz on each shell gives a convergent geometric series with ratio $2^{2r+1/2-s/2}$. This would make $F$ continuously differentiable through order $2r$, a contradiction. Thus at those exponents even a uniform algebraic upper envelope fails. This implication gives a subsequence obstruction and does not furnish the fixed-width pointwise lower bound on the half-plane.

### Numerical atlas and precision

For each real transverse mesh point, diagonalize the two-component Bloch Hamiltonian. Form the rectangular factors $F_\pm[(x,\alpha),j]=e^{ik_jx}u_{\pm,\alpha}(k_j,k_y)/\sqrt{N_x}$. Each compressed covariance is its factor times its adjoint. We square the singular values of each factor independently using LAPACK's classical SVD. The corresponding left singular vectors give the site weights summed over both orbitals. Opposite-endpoint probabilities are never obtained by subtracting an occupied eigenvalue from one. The sign convention for the entanglement energy is $\log[(1-\nu)/\nu]$. Reversing the independent hole rank matches the ascending particle rank when calculating this ratio.

There are 166 model-width scans (63 analytic zero, 68 resolved minimum estimates, 35 below the adopted floating-point resolution). The primary and deformed sequences reach $W=64$ and include widths 1, 2, 4, 6, 8, 10, 12, 16, 24, 32, 44, 64. Additional mass/reflection controls reach 16. Each scan includes both momentum signs and adds the exact rational roots to the regular grid. Tables retain the raw particle and hole minima, the coarser grid, all sampled local-minimum refinements when resolved, and a doubled-$N_x$ check at the minimizing candidate. A separate refinement spans 384 full-circle spacings at $N_x=288$, with adaptive searches of all positive-half-grid minima and explicit endpoints. The symmetry $H(-k_x,-k_y)=\sigma_z H(k_x,k_y)\sigma_z$ establishes that particle and hole spectra are even in $k_y$ up to transverse reflection. These numerical searches give converged *estimates*; positivity and exact zeros follow from the analytic classification.

For $m=-1.5$, comparison of grids gives:

| $W$ | full 48-point grid minimum | refined original (96 points + adaptive) | independent 384-point + adaptive | particle at $k_y=0$ (85 decimal digits) |
|---:|---:|---:|---:|---:|
| 2 | $4.92854\,10^{-4}$ | $4.92854\,10^{-4}$ | $4.92854\,10^{-4}$ | — |
| 4 | $8.05574\,10^{-8}$ | $8.05574\,10^{-8}$ | $8.05574\,10^{-8}$ | $8.0557433293570\,10^{-8}$ |
| 8 | $7.40284\,10^{-16}$ | $7.3923230\,10^{-16}$ | $7.3923230\,10^{-16}$ | $1.3273216864063\,10^{-15}$ |
| 12 | $3.11337\,10^{-24}$ | $3.11337\,10^{-24}$ | $3.1133\,10^{-24}$ | $1.7978148487515\,10^{-23}$ |

The minimizing momentum moves off zero between widths 4 and 8. At width 12 the optimum is broad on the scale resolved by the SVD, and the minimizer's last digits vary. For $m=-1.02,W=6,k_y=0$, the independent high-precision calculation yields $4.8711191473863\,10^{-28}$ at both $N_x=96$ and 160. The high-precision results are finite-$N_x$ numbers; selected $N_x$ repeats test discretization. Direct global double-precision diagonalization cannot resolve these occupations by ordinary relative eigenvalue accuracy. We classify SVD probability estimates below $(16\epsilon_{\mathrm{mach}}\sqrt{2WN_x})^2$ as unresolved unless the analytic classification proves an exact zero. This scale is a conservative numerical diagnostic and carries no interval-arithmetic guarantee. Individual vector weights inside near-degenerate clusters depend on the numerical basis; sums over the cluster are invariant.

![Separately computed particle and hole minima](figures/spectral_margins.png)

The upper panels show resolved positive minimum estimates. The lower panel displays exact-zero, resolved and unresolved classifications through $W=64$. In the atomic control all widths have analytic zeros. The data retain every status, mesh and raw probability.

![Momentum resolved particle and hole probabilities](figures/spectral_momentum.png)

At $W=4$, circles and crosses display the three lowest particle and hole ranks. The vertical dashed lines represent exact zero slices for all three ranks, without assigning any plotting floor.

![Entanglement dispersion and cut localization](figures/spectral_flow.png)

At $W=16$, warm and cool colors locate modes at the left and right cuts. For $\tau=1$ the left-cut chiral branch rises with $k_y$. Its two-point slope between $k_y=\pm\pi/24$ is $+2.474,+1.989,+2.433$ at $m=-1.5,-1,-0.5$, respectively; reflection changes their signs. Trivial models retain a gap near zero entanglement energy. Coupling between opposite edges can make an avoided crossing at finite width. The plotted color is the difference in probabilities on the first and last physical sites, not a full-edge localization length.

![Local endpoint measure at boundary and interior cells](figures/spectral_core.png)

The local particle measure is $\mu_A^+(I)=\int (dk/2\pi)\operatorname{tr}_A\mathbf{1}_I(C_W(k))$, with analogous $\mu_A^-$ for holes. Each has total mass two. The empirical measures include both sectors, microscopic boundary/near-boundary/central/opposite sites and two tangential quadratures. At $W=16$, threshold $10^{-18}$, half-grid twist, the boundary/interior particle weights are $(1.21\,10^{-7},0.900)$ at $m=-1.5$, $(6.69\,10^{-7},0.937)$ at $m=-1$, $(1.62\,10^{-6},0.877)$ at $m=-0.5$, and $(7.70\,10^{-8},0.915)$ at $m=2.5$. Deep near-deterministic modes can carry order-one weight at the center while giving much smaller weight at the edge. At threshold $10^{-9}$ for $m=-0.5,W=16$, moving the tangential grid half a step changes the boundary weight from $0.01560$ to $0.00517$, illustrating sensitivity to the quadrature near the exceptional momentum. The finite-mesh atom at the sampled exact slice has weight proportional to $1/N_y$ at fixed $W$ and vanishes in the continuum. Appended design points are omitted from all measure integrals. These spectral weights alone do not determine the buffered CMI.

Each supplementary atlas row shows resolved positive minima versus width, the three lowest particle/hole branches at $W=4$, the entanglement spectrum at $W=16$, and the boundary/central endpoint weights at $W=16$. Teal and ochre identify boundary and center in the last column; solid circles and dotted crosses distinguish particles and holes. [Primary masses](figures/spectral_atlas_chiral.png) · [Fine mass scan](figures/spectral_atlas_fine.png) · [Trivial controls](figures/spectral_atlas_trivial.png) · [Deformations](figures/spectral_atlas_deformed.png) · [Reflected models](figures/spectral_atlas_reflected.png).

Recreate the atlas from the follow-up directory with the following commands. The precision script requires mpmath. The raw arrays, cumulative measures, minima, independent refinements and high-precision values are stored in the corresponding spectral files under the data directory.

    python3 scripts/run_spectral.py
    python3 scripts/refine_spectral.py
    python3 scripts/check_spectral_precision.py
    python3 scripts/plot_spectral.py
    python3 -m pytest -q tests/test_strip_spectrum.py

## An obstruction from a local function of the covariance

**Theorem (noiseless exceptional slices).** For the isotropic, gapped QWZ model with an isolated slice $m+\cos k_*=0$, the whole-exterior CMI of one two-orbital site on the straight boundary admits no exponential upper bound in its graph buffer radius in the infinite half-plane. The same conclusion holds on every tangentially infinite strip of width $W\ge2$. This includes the quadratic touch at $m=-1$ and both simple zero slices at $m=-0.5$. The statement tests an individual fixed core. It rules out any property requiring such a bound for every fixed core. The argument on the half-plane uses its own infinite-dimensional operator.

### From a conditional entropy to boundary Fourier coefficients

Write $X=AB_\ell$, $O=R\setminus X$ and $T=C_R$ for the moment. In finite volume let $G=(t+T)^{-1}$, $M_R=G_{AA}$, and $M_X=[(t+T_X)^{-1}]_{AA}$. The inverse principal-minor identity gives
$$
 M_R-M_X=G_{AO}G_{OO}^{-1}G_{OA}\succeq t G_{AO}G_{OA}.
$$
The positive path $M_u=(1-u)M_X+uM_R$ obeys $M_u\preceq I/t$. Integrating $\operatorname{tr} M_u^{-1}(M_R-M_X)$ yields
$$
  D^+_\ell(t)=\log\det M_R-\log\det M_X\ \ge\ t^2\|G_{AO}\|_{\mathrm{HS}}^2 .
$$
The hole contribution obeys the same inequality with $T=I-C_R$. The CMI is the integral of the two positive log-determinant differences. For example, Jacobi's identity gives $\det M_X=\det(t+T_{X\setminus A})/\det(t+T_X)$. In the conditional entropy difference, integrating these log ratios for the particle and hole reproduces $-x\log x-(1-x)\log(1-x)$; common terms at infinity cancel.

Put $f(0)=0$, $f(x)=x\log(1+1/x)$ for $x>0$. This bounded continuous function equals $\int_0^1 x/(x+t)\,dt$. On the off-diagonal block, the identity term vanishes. Cauchy–Schwarz in the unit-length integration interval proves the exact bound
$$
 \boxed{\ \eta_\ell\ \ge\ \|f(C_R)_{AO}\|_{\mathrm{HS}}^2+
      \|f(I-C_R)_{AO}\|_{\mathrm{HS}}^2.\ }
$$
Using the two squared norms separately preserves their positivity. The proof allows deterministic occupations.

For an increasing finite exhaustion of a fixed infinite marginal, hold $X$ fixed and enlarge the exterior. Strong subadditivity and the chain rule make its CMI increase to a finite limit bounded by $2\log d_A$. The zero-padded compressions of $T$ converge strongly and have norm at most one. Polynomial approximation on $[0,1]$ gives strong convergence of $f(T_n)$ to $f(T)$ (and likewise for compressed holes). Apply the finite bound to any finite list of exterior targets, take the exhaustion limit, then take the supremum over the lists. Thus the bound holds on a tangentially infinite strip and on an infinite half-plane.

Write $C(k)$ for the tangential momentum fiber in either geometry and $P_A$ for its rank-two projection at transverse site zero. Define $F(k)=\operatorname{tr}[P_A f(C(k))P_A]$. Its Fourier coefficient at $y$ is the trace of the corresponding real-space block on the same edge. For $|y|>\ell$,
$$
 |\widehat F(y)|\le\sqrt{2}\,\|f(C_R)_{A,(0,y)}\|_{\mathrm{HS}}
      \le\sqrt{2\eta_\ell}.
$$
Exponential CMI for all large radii would therefore force exponential Fourier coefficients and a holomorphic periodic extension of $F$ to a strip about the real axis. To refute every exponential upper bound it suffices to exhibit a real nonanalytic point of this scalar function. This implication uses the entire exterior in the CMI.

### A nonanalytic boundary trace at the exceptional slice

In the isotropic model set $a=m+\cos k$, $b=\tau\sin k$, $z=e^{-ik_x}$. In the ordered basis of $\sigma_y$ eigenvectors the Bloch Hamiltonian has diagonal entries $b,-b$ and off-diagonal entries $a+z,a+z^{-1}$. At $a=0$, $E=\sqrt{1+b^2}$ is constant and the band projector has range one in the transverse direction. A normalized positive-energy band vector is proportional to $(z,E-b)^T$. It is supported on cells zero and one and has nonzero amplitude at the boundary site. Compression preserves it as a null vector of the occupied-band covariance for both a half-line and any strip with $W\ge2$.

With $P$ the full-line occupied projector at this momentum and $Q$ the geometric projection, $C=QPQ|_Q$ satisfies $C-C^2=QP(I-Q)PQ|_Q$. This operator has finite rank at the exceptional slice because only finitely many orbitals cross the cut(s). The spectral theorem then gives finitely many eigenvalues in $(0,1)$ and isolates zero from the remainder of the spectrum. In particular, zero can have infinite multiplicity. Around $k_*$, the parent gap makes $C(k)$ norm analytic, uniformly in transverse momentum before compression. A fixed small circle around zero therefore defines a norm-analytic Riesz projection $L(k)$ onto the whole low cluster, even with an infinite-dimensional fiber. The dimer ensures $w(0)>0$, where $q=k-k_*$ and $w(q)=\operatorname{tr}_A L(k)$.

For sufficiently small real $q\ne0$, $a\ne0$ and $C(k)$ is injective. Indeed, extend a hypothetical zero mode by zero from the half-line. Positivity of the full projector makes it a full-line positive-band vector. Its components $v_j(z)$ have nonnegative Fourier powers and belong to the Hardy space $H^2$ of the disk. The band equation on the unit circle would give
$$
    ((Hv)_j)^2=E^2 v_j^2,\qquad E^2=1+a^2+b^2+a(z+z^{-1}).
$$
Multiplication by $z^2$ clears all Laurent poles. Both sides now belong to $H^1$, since products of $H^2$ functions belong to $H^1$. Boundary Fourier uniqueness gives the identity throughout the disk. For a nonzero component the ratio $(Hv)_j/v_j$ is meromorphic there, including at zero. Its square cannot have the simple pole of $E^2$ at zero. A finite-strip vector is a special case. Injectivity here allows positive eigenvalues to accumulate at zero.

Consider the nonnegative scalar $b_0(q)=\operatorname{tr}_A[C(k)L(k)]$. This is real analytic, vanishes at zero and is strictly positive at nearby nonzero $q$, by injectivity and $w(q)>0$. Thus $b_0(q)\sim c q^{2r}$ for an integer $r\ge1$ and $c>0$. The largest low-cluster value $d(q)=\|C(k)L(k)\|$ is $O(|q|)$ by norm analyticity. With the positive low-cluster spectral measure localized on $A$, monotonicity of $f(x)/x$ and scalar concavity of $f$ give
$$
 b_0\log(1+1/d)\ \le\ g(q)=\operatorname{tr}_A[f(C(k))L(k)]\ \le\
 b_0\log(1+w/b_0).
$$
The upper bound follows by normalizing this measure to mass one and applying Jensen's inequality. These bounds place $g(q)$ between positive constant multiples of $|q|^{2r}\log(1/|q|)$ near zero. No real-analytic Taylor series has this behavior. The contribution from the complementary cluster is analytic by the holomorphic functional calculus on a neighborhood of its spectrum separated from zero. Consequently $F(k)$ is nonanalytic at $k_*$, proving the theorem. This does not select a CMI power law or a numerical exponent.

### Scope and the remaining positive-bound problem

More generally the argument uses three local facts at one tangential momentum: an isolated zero cluster, nonzero core weight in that cluster, and injectivity on a punctured momentum neighborhood. A compact transverse mode and finite-rank cross-cut coupling supply the first two facts at the isotropic exceptional slice. A rational projector without unit-circle poles also has finite-rank cross-cut coupling, since its outer Fourier tails are finite sums of polynomials times geometrically decaying powers. At such an anisotropic slice the same conclusion follows when the compact null mode touches the chosen core and neighboring momenta have a nonsquare energy with an odd-order zero or pole inside the disk. The Hardy argument applies verbatim after clearing poles. The spectral atlas identifies which deformations meet these hypotheses. A missing exact slice in a finite tangential mesh does not remove the continuum nonanalyticity.

For isotropic $m=-1.5$, the exceptional-slice proof has no point at which to start. A fixed strip has a positive continuum margin, while the half-plane compression can accumulate at zero through deep bulk modes. A positive half-plane result would follow from a uniform integrated locality estimate on the *difference* of the core resolvent log determinants, for example
$$
  \int_0^1 \sum_\pm D_\ell^\pm(t)\,dt\ \le\ C_A e^{-\ell/\xi}
$$
in growing half-plane geometries, together with the corresponding large-$t$ estimate. For $t\ge1$, expand about $t+1/2$: the contraction $(1/2-C)/(t+1/2)$ has norm at most $1/(2t+1)$; exponential spatial decay of the gapped covariance persists for a small exponential spatial conjugation uniformly about this base point. The resulting resolvent off-diagonal bound is $O((t+1/2)^{-2} e^{-c\ell})$ in the core-to-exterior norm, using the resolvent identity once to remove the identity term. The Schur formula, $G_{OO}^{-1}\preceq(t+1)I$, and $M_u^{-1}\preceq(t+1)I$ then yield an integrable large-$t$ exponential upper bound. Concretely one may conjugate by a truncated Lipschitz distance weight and take its cutoff to infinity; the exponential row and column sums of the parent kernel control the perturbation of the operator norm uniformly in the compression. The unresolved estimate concerns small $t$ after integration, with core weight and propagation controlled together, uniformly in width. A scalar endpoint spectral-weight estimate alone need not bound this Schur difference.

### A quantitative two-cell example

For $W=2$ the single occupied-covariance eigenvalue approaching zero satisfies $\lambda_{\min}\asymp |a|^4$. To see the order, keep $b$ temporarily fixed, put $e=\sqrt{1+b^2}$, and write the two-component trial vector as $(u_0+u_1z,v_0+v_1z)$. Its overlap with the negative band, up to a smooth multiplier bounded above and below, is
$$
 H_a(z)=-(a+z^{-1})(u_0+u_1z)+(E(z)+b)(v_0+v_1z).
$$
The smallest eigenvalue is the square of the least singular value of this normalized overlap map from the four coefficients to $L^2$ of the circle. At $a=0$ the image of the unnormalized map is the span of $z^{-1},1,z$, and its null vector is proportional to $(u_1,v_0)=(e+b,1)$ with $u_0=v_1=0$. On this trial vector the first-order change is a combination of $z^{\pm1}$, so a first-order correction to the coefficients cancels it. This gives a singular value $O(a^2)$. Conversely the normalized minimizing vector approaches this isolated null line. Expand
$$
 E(z)=e+\frac{a(z+z^{-1})}{2e}
       +a^2\left(\frac1{2e}-\frac{(z+z^{-1})^2}{8e^3}\right)+O(a^3).
$$
The coefficient of $z^{-2}$ in $H_a$ is $-a^2 v_0/(8e^3)+O(a^3)$, so its norm is at least a constant times $|a|^2$. The estimates are uniform in $b$ near its slice value and apply with the physical $b(k)$. At $W=2$ the near-zero eigenvalue is simple and the associated boundary weight stays positive, so the scalar boundary trace has a leading nonanalytic term $c q^p\log(1/|q|)$ with $c>0$, $p=4$ at simple zeros and $p=8$ at the quadratic zero. This follows from the analytic Taylor expansions of the eigenvalue and its core weight.

This cusp even gives a weak algebraic CMI lower bound at fixed $W=2$. The real Fourier series of $-\log(2|\sin(q/2)|)$ has nonzero coefficients $1/(2|y|)$ for $y\ne0$. Localizing the singularity by a smooth cutoff and multiplying by the even-order factor $q^p$ gives a nonzero constant times $|y|^{-p-1}$ at leading order (equivalently, multiply by $(2-2\cos q)^{p/2}$ and take $p$ finite differences). Smooth pieces decay faster than any power. Translating each singularity contributes its phase $e^{-iy k_*}$. The squared magnitudes of the finite sum of these distinct phases have a positive Cesàro mean, since the diagonal coefficients are nonzero. Summing $|\widehat F(y)|^2/2$ over $\ell<y\le2\ell$ in the boxed inequality gives $\eta_\ell\ge c'\ell^{-(2p+1)}$ for all sufficiently large $\ell$, with an unspecified positive constant. Thus exponents 9 and 17 are lower-bound exponents for the two-cell strip. The CMI can decay considerably more slowly. This derivation supplies neither an exact CMI exponent nor a uniform-in-width coefficient.

The spectral analysis gives a stronger lower bound at width two by working directly at small $t$ before integrating. Independent finite checks use full finite matrices and graph-ball marginals on $48\times48$ parents. Across 72 combinations of four masses, $W=2,4$ and nine radii $2\le\ell\le18$, the particle-plus-hole filter bound is below the direct CMI in every stored row. The largest independent entropy versus resolvent discrepancy is $1.17\times10^{-12}$, comparable to the smallest direct-minus-bound margin. At $W=2$, $\ell=8$ the two quantities are $4.016\times10^{-5}$ and $4.416\times10^{-7}$ for $m=-0.5$, and $9.927\times10^{-6}$ and $1.658\times10^{-8}$ for $m=-1$. Singular values of the occupied overlap, squared only at the end, give $\lambda_{\min}/a^4=0.0078121$ and $0.0020691$ at $q=0.005$ for $m=-1$ and $-0.5$, respectively. The proof determines the infinite-geometry behavior; these comparisons check the algebra and the implementation. Numerics and slice data are reproducible with `scripts/check_endpoint_obstruction.py`.

![Finite-torus check of the filter bound and approach to the two-cell endpoint.](figures/obstruction_checks.png)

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

For adjacent resolved radii we propagate both endpoint intervals into $\log(\eta_1/\eta_2)$ and invert only positive slope bounds. At $m=-1.5$ the last direct pair 16–18 gives $\xi_{\mathrm{eff}}=0.890$ with diagnostic interval $[0.760,1.03]$. At $m=-1$ it grows from 2.64 (16–18) to 5.15 (36–40), where the interval is approximately $[4.06,6.87]$. At 44–48 the point estimate is 6.05 and its upper endpoint becomes infinite. At $m=-0.5$ the 36–40 estimate is 9.30 with interval approximately $[9.05,9.55]$, and the 56–64 pair gives 14.76 with interval $[14.29,15.27]$. The corresponding effective powers near the last two windows are about 4.08 and 4.06.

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

## Whole-exterior MI, complete shields and disk controls

The one-particle correlation across the partition gives both an upper and a lower control on the MI. Write $T=C_{A\cup C}$, $a=T_{AA}$, $V=T_{CA}$ and $r=2|A|$. Let $T_0=a\oplus T_{CC}$. In natural logarithms $-h''(x)\ge4$ for the binary entropy. Concavity of $\operatorname{tr}[h(T)+2T^2]$ applied to $T$ and its conjugate by $I_A\oplus(-I_C)$ gives
$$
 I(A:C)=\operatorname{tr}[h(T_0)-h(T)]\ \ge\ 4\|V\|_F^2 .
$$
The perturbation has rank at most $2r$ and trace norm $2\|V\|_1$. Interlacing bounds the absolute spectral counting-function difference by $2r$, and its integral is at most $2\|V\|_1$ by the eigenvalue trace-norm inequality. Integrating against $|h'|$, largest near the endpoints, bounds MI by $4r h(\min[1/2,\|V\|_1/(2r)])$. Exponential decay of the parent projector bounds the sum of squared correlations to **all** exterior sites. Since $\|V\|_1\le\sqrt r\|V\|_F$, this proves exponential MI at fixed core for every gapped model here, uniformly in width and exterior size. Every exterior site in the strip and disk geometries used here is also physically separated from the core.

For small MI a sharper upper estimate controls the data. For either particle or hole let $a_s,c_s$ be the corresponding diagonal blocks and $\alpha_s=\lambda_{\min}(a_s)>0$. The block determinant identity expresses MI as an integral over the sum of $-\log\det(I-L_s)$, with
$$
 L_s=(t+a_s)^{-1/2}V^\dagger(t+c_s)^{-1}V(t+a_s)^{-1/2}.
$$
Set $u=2\|V\|^2/\alpha_s$. The Schur complement is at least $tI$ below $u$, and $\|L_s\|\le1/2$ above $u$. Integrating $r\log(1+1/t)$ on the first interval and $2\|V\|_F^2/[t(t+\alpha_s)]$ on the second bounds each sign by
$$
 r[(1+u)\log(1+u)-u\log u]+\frac{2\|V\|_F^2}{\alpha_s}\log(1+\alpha_s/u).
$$
Take the smallest of the summed expression, the rank bound and $2S(A)$. The bounds hold in exact arithmetic. The two bound columns in the CSVs are their floating-point evaluations. An independent MI approximation uses an orthonormal block Krylov basis seeded by the entire $V$. Applying the exterior covariance uses a zero-padded parent Fourier transform with an exterior mask on both sides. Data processing makes the exact projected MI a lower approximation that increases with the nested subspace. The two recorded sizes (8 and 20 blocks), and quadrature orders (8 and 12), test different errors. Integrating down to $t=e^{-36}$ omits at most $2r[(1+t)\log(1+t)-t\log t]$ there. The analytic bracket remains informative when this coarse absolute quadrature allowance exceeds the signal. Close agreement of the two Krylov sizes does not certify the remaining error.

| Mass | Wide-strip MI, radius 20 | Pure-parent MI, radius 20 | Wide-strip MI, radius 40 | Parent MI inverse slope, 20–40 |
|---:|---:|---:|---:|---:|
| −1.5 | $2.46\,10^{-12}$ | $4.92\,10^{-12}$ | $4.51\,10^{-22}$ | 0.892 |
| −1 | $3.71\,10^{-14}$ | $7.40\,10^{-14}$ | $4.93\,10^{-26}$ | 0.731 |
| −0.5 | $5.44\,10^{-9}$ | $1.09\,10^{-8}$ | $1.91\,10^{-15}$ | 1.346 |
| +2.5 | $3.57\,10^{-8}$ | $7.14\,10^{-8}$ | $1.28\,10^{-13}$ | 1.595 |
| +3 | $8.28\,10^{-12}$ | $1.66\,10^{-11}$ | $5.83\,10^{-21}$ | 0.949 |

These are 20-block estimates in nats, with a $192\times240$ parent and $W=64$ for the strip, and a full $96\times144$ torus for the bulk column. At $m=-1$, radius 40, the strip analytic bracket is approximately $[2.56\,10^{-26},1.21\,10^{-23}]$. Deep values describe a finite FFT kernel. The method resolves small correlations without subtracting extensive entropies, until the input Fourier coefficients themselves reach transform roundoff. Equal direct gaps at $-1.5,-0.5,+2.5$ coexist with distinct bulk MI slopes. More decisively, $m=-1$ has a shorter parent MI length on this window than $-1.5$, alongside its provable obstruction to exponential boundary CMI. The bulk MI range alone cannot order the boundary CMI tails. [Matched MI and analytic intervals](data/matched_mi.csv) · [Other widths and circumferences](data/exterior_mi.csv)

![Whole-exterior MI and core-shape controls. The upper panels compare 20-block estimates for a wide strip and a complete pure torus. The fixed-strip panel includes buffers spanning both cuts. The last panel uses dense marginal entropies.](figures/mi_geometry.png)

### Pure parent and reduced interior

For a pure tripartition $ABC$, complementary entropies give $\eta=S(A)+S(AB)-S(B)=I(A:C)$. With $AB$ fixed, restricting the exterior to $C'$ can only reduce CMI, by the chain rule. Every reduced interior ball with its entire parent buffer present inherits the parent exponential bound by this argument. The missing sites of a boundary-truncated ball would belong to the original conditioning system. Tracing them out allows either ordering between the two CMIs.

We evaluated 266 dense rows on a $24\times36$ parent, $W=9$, for the 13 isotropic masses, with one-site boundary and interior cores. Four masses also have a depth-one site, a tangential pair and a bent triple. At $m=-1.5$, radius four, the CMIs for boundary, depth one, depth four, pair and bent triple are $0.000769,0.001011,0.001460,0.001036,0.001495$ nats. The complete-buffer interior example is below its parent value $0.001643$. Across complete-buffer rows the largest reduced-minus-parent CMI is $-5.87\,10^{-5}$ nats. At $m=-1$, radius eight, the cut-truncated edge has $4.69\,10^{-6}$ against $2.12\,10^{-6}$ in the full parent. The parent entropy table uses purity for efficient computation. A small independent test diagonalizes all four unconstrained regions and checks the identity directly. [Geometry and entropy table](data/geometry_controls.csv)

### Disk-boundary transfer test

Digitized disks of radii 5, 8 and 10 on a $48^2$ parent give 120 dense measurements at a rightmost site and one layer inward. In these placements a shortest Manhattan path to each retained site exists inside the disk. At buffer radius six and boundary depth zero the CMI for $m=-1.5$ is $4.09,6.43,5.68$ in units of $10^{-5}$ as the disk grows. At $m=-1$ it is $4.58,5.40,5.63$ in the same units. At $m=-0.5$ it is $6.34,7.81,8.64$ in units of $10^{-4}$. The comparable $-1.5,-1$ values at this radius explain why these disks cannot adjudicate the asymptotic straight-edge difference. Digitization at a tip and finite curvature are appreciable. The adjacent angular sectors used for $J$ are a separate construction. An explicit full Yang deformation family and a growing-radius disk theorem remain open tests. [Disk entropies and partitions](data/disk_buffer.csv)

![Buffered disk CMI for three digitized radii and two microscopic placements. Line style encodes radius and color encodes mass.](figures/disk_buffer.png)

## Chirality and directional modular propagation

The isotropic $m=-1.5$ candidate combines a strictly faithful fixed-width strip with a nonzero disk modular commutator and directed real modular-time propagation. These measurements involve distinct marginals of the same noiseless ground state. The disk includes three adjacent sectors and probes the bulk chiral response. The cylinder calculation uses its own reduced density operator.

### Disk commutator and entropy response

The torus disk is centered halfway between sites in both coordinates, with the baseline sector angle 0.163 radians and clockwise $A,B,C$ sectors of $120^\circ$. Diagonalize the actual $AB$ and $BC$ covariances, form their one-particle logarithms with symmetric occupation cutoff, embed each into the whole disk, and evaluate $-2\operatorname{Im}\operatorname{tr}(C_D h_{AB}h_{BC})$. Independently evolve $C_D$ by $e^{-is h_{AB}}$ and difference $S_{BC}(s)$ symmetrically. The integer $C$ comes from Berry-link plaquettes of the occupied band. The comparison to $\pi C/3$ uses the gapped ground state, the adjacent-region disk and the chosen orientation.

| Ground state | Mesh gap | $C$ | $J$ at radius 12, $48^2$ |
|---|---:|---:|---:|
| $m=-1.5$ | 1 | +1 | 1.047197544 |
| $m=-1$ | 2 | +1 | 1.047197315 |
| $m=-0.5$ | 1 | +1 | 1.047170400 |
| $m=-1.5$, reflected | 1 | −1 | −1.047197544 |
| $m=-1.5$, $a_x=0.7$ | 0.99973 | +1 | 1.047197123 |
| $m=-1.8$ | 0.4 | +1 | 1.044182501 |
| $m=-1.2$ | 1.6 | +1 | 1.047196387 |
| $m=2.5$ | 1 | 0 | $-3.78205\times10^{-5}$ |
| $m=3$ | 2 | 0 | $-2.12494\times10^{-8}$ |

For $m=-1.5$, $J=1.043915206$ at radius 4, and the entropy derivative at step $10^{-3}$ is 1.043915209. At step $3\times10^{-4}$ the discrepancy is $8\times10^{-12}$. At radius 12, $J$ differs from $\pi/3$ by $7.6\times10^{-9}$ with cutoff $10^{-11}$. Changing the cutoff to $10^{-8}$ or $10^{-14}$ changes $J$ by $2.5\times10^{-7}$ or $3.2\times10^{-10}$. Increasing the parent from $48^2$ to $64^2$ changes the default radius-12 result by $6.0\times10^{-13}$; the radius-15 result on $64^2$ is 1.047197550. Dependence on disk size is appreciably larger near the phase boundary, exemplified by $m=-1.8$. Exact A1 in the disk construction would preclude this nonzero limiting response. A bound on approximate A1 or on a microscopic boundary CMI addresses a different statement.

### Regulated boundary maps

At the cut $x=0$ the orbital-1 parity at $y=0$ evolves under the true compressed covariance. Write $h=\log[(1-C_R)/C_R]$, evolve its one-particle vector by $e^{ish}$, and evaluate the two- and four-insertion contours as rank-two and rank-four determinants, respectively. Translation along the cylinder evaluates all targets by a tangential FFT. For the rank-one pure parent the quarter-power insertions project each expectation onto the same vector and the connected contour vanishes identically. The raw marginal maps retain $F,s,y,Q$, the disconnected baseline $Q^2$, signed $G=F-Q^2$, its magnitude and the temporal change $F(s,y)-F(0,y)$. The bounds below use unit-norm parity probes. Increasing $y$ is the positive lattice tangent. Translating the evolving source to $y$ and placing the static target at zero reflects the reported displacement.

![Signed regulated boundary OTOCs at equal geometry. Color clips outside the displayed symmetric range.](figures/dynamics_maps.png)

At $s=12$, $W=10$, $L_x=64$ and $L_y=256$, the $m=-1.5$ ridge peaks at $y=-12$ with $G=-0.036323$. The opposite cut and the reflected parent put the same peak at $y=+12$. After reflecting $y$, the maximum map discrepancies for opposite cut and reflected parent are $1.74\times10^{-11}$ and $1.36\times10^{-11}$. The $m=-1$ and $-0.5$ ridges peak at $-14,-8$ with $G=-0.031504,-0.013160$. The same-Chern deformation $a_x=0.7$ peaks at $-15$ with $G=-0.015148$. The gap-matched trivial control has peaks at $+7$ and $-7$ of magnitudes 0.010724 and 0.001881. Probe choice also changes the ridge. For $m=-1.5$ the $+\sigma_y$ orbital peaks at $-27$ with $G=-0.023960$, while the $-\sigma_y$ orbital has a much smaller peak $+0.000737$ at $-12$. Neither the strength nor directional asymmetry alone quantifies topology.

At $s=12$ the candidate's peak remains at $-12$ for $W=10,16,24$; magnitudes are 0.036322685, 0.036324790 and 0.036324791. At fixed $W=10$ the change from $L_y=128$ to 512 is below $2.3\times10^{-10}$ at that peak, and changing $L_x=32$ to 64 at $L_y=256$ changes it by $2.5\times10^{-9}$. Replaying the original $32\times256$ map on the 25 common time rows gives exactly the archived $F,Q$ values in this environment. The maximum imaginary residual of any new $F$ map is $3.7\times10^{-17}$.

### A moving maximum can outlive its fixed threshold

Each signed direction is searched separately on $1\le |y|\le L_y/4$. A radius is the largest coordinate whose magnitude exceeds the chosen absolute threshold. Empty entries mean no crossing in the search window. The archive includes both the $|G|$ and temporal-change definitions, each at 0.005, 0.01, 0.02 and 0.04. The late candidate run uses $L_x=64$, $W=10$, $L_y=4096$.

| $s$ | Ridge $y$ | Peak $\lvert G\rvert$ | Radius at 0.005 | Radius at 0.01 | Radius at 0.02 |
|---:|---:|---:|---:|---:|---:|
| 32 | −30 | 0.026129 | 77 | 33 | 31 |
| 64 | −60 | 0.017799 | 70 | 63 | — |
| 128 | −118 | 0.012307 | 126 | 119 | — |
| 256 | −235 | 0.007904 | 236 | — | — |
| 384 | −351 | 0.006298 | 352 | — | — |
| 512 | −467 | 0.005197 | 468 | — | — |
| 640 | −584 | 0.004568 | — | — | — |
| 768 | −700 | 0.004082 | — | — | — |

![Disk convergence, ridge versus fixed crossings, and late peak amplitude. The horizontal dashed lines are the four thresholds.](figures/dynamics_convergence.png)

The last sampled 0.01 crossing is at $s=176$; it is missing from $s=192$ onward. Linear fits to the ridge give slopes $-1.000$ at $s=4$–12, $-0.91190$ at 64–256, and $-0.90917$ at 128–768. The latter fit has maximum position residual 0.49 sites. A descriptive log-log amplitude fit on 128–768 has slope $-0.610$. These finite windows do not identify an asymptotic decay law. At $s=768$, raising $L_y$ from 4096 to 8192 leaves the ridge at $-700$ and changes its magnitude by $2.6\times10^{-11}$. Raising $W$ to 16 at $L_y=4096$ changes the amplitude by $1.1\times10^{-7}$. At $L_y=2048$ the main ridge eventually leaves the conservative $L_y/4$ window; the missing outer branch in those rows is a geometric limitation. For the $W=24$ band nearest zero with largest $x=0$ weight, a centered difference at $k=\pm2\pi/1024$ gives $dh/dk=2.48480$. The sign in the fixed-source FFT makes its central-branch velocity $-2.48480$. Its magnitude corresponds to a faster feature that can influence early threshold radii; the dominant late peak moves more slowly. Reflection changes the central-branch velocity to $+2.48480$.

For a rank-one source, let $w_j=|u_j|^2\sqrt{p_j(1-p_j)}$ and $w=\sum w_j$. Changing arbitrary phases of capped modes changes $F$ by at most $2\sqrt{8a(2w-a)}$, $a=\min(w,2\sum_{\mathrm{capped}} w_j)$. This follows from the weighted parity norm and includes exactly deterministic modes with zero weight. At $s=12$ the candidate's $10^{-11}$ guard is $4.28\times10^{-5}$; changing to $10^{-14}$ changes its peak by $6.8\times10^{-9}$. An independent, direct four-insertion determinant at three late points uses separately computed occupied and empty factors. It takes the small probabilities from squared singular values on each side and uses a Hermitian diagonalization in the middle. Its smallest nonzero particle and hole occupations are both $5.0\times10^{-20}$ on this finite strip, its basis-unitarity residual is $1.02\times10^{-14}$, and the band-completeness residual is $7.8\times10^{-16}$. At $s=768$, $y=-700$, the resulting $G=-0.004082017042$ at cutoff $10^{-29}$, with no capped modes; the primary FFT gives $-0.004082016968$ at $10^{-11}$. Precision checks refer to the supplied finite covariance and are empirical double-precision comparisons.

### Actual marginal-flow error and a finite circuit witness

For the small cylinder ($24\times32$, $W=6$), diagonalize each actual graph-ball marginal, evolve the same local parity there and embed it in the full cylinder. For the difference $Z=O_R(s)-O_{AB_\ell}(s)$, evaluate $E=\|\rho_R^{1/4} Z\rho_R^{1/4}\|_2$ by three two-insertion contours, storing the raw signed $E^2$. The direct whole-exterior CMI supplies the input to Theorem 3. At $s=1$ the candidate yields the following results.

| $\ell$ | CMI | $E$ | Theorem 3 ceiling |
|---:|---:|---:|---:|
| 2 | 0.0228827 | 0.102468 | 2 |
| 4 | 0.000751190 | 0.019966 | 2 |
| 6 | $3.27976\times10^{-5}$ | 0.005793 | 1.094917 |
| 8 | $1.92302\times10^{-6}$ | 0.001616 | 0.558378 |

The full grid includes $s=0,0.25,1,4$, two signed targets and three controls. At positive times all computed weighted errors lie below their ceilings. At $s=0$ the exact error vanishes and raw squared errors range from $-2.22\times10^{-16}$ to $2.22\times10^{-16}$. At $\ell=8$, the candidate errors for $s=0.25,4$ are 0.0002456 and 0.14967. Since the fixed-width candidate has exponential CMI, its analytic strip covariance margin also permits exponential static clustering for the target: the purification's scalar functions are analytic on its spectral interval, and exponentially accurate polynomials of the spatially decaying covariance give exponential tails. Under the regularized-velocity theorem's hypotheses one then has $v_B^{\mathrm{reg}}\le2\pi\xi_M$ with the corresponding strip constants. The half-plane candidate has no established uniform $\xi_M$. The sampled peaks and threshold crossings do not determine $v_B^{\mathrm{reg}}$.

As a finite-instance check, the archived Gaussian purification algorithm evaluates a uniform static correction for all even exterior contractions. For the candidate at $W=10$, $64\times4096$, the doubled-Slater overlap for a target-centered ball of radius strictly less than eight is 0.99999944543, yielding $\chi(8)=0.001110181$. A nearest-neighbor circuit of depth $D$ approximating the modular unitary in ordinary operator norm to $\epsilon$ would imply $|G|\le8\epsilon+\chi(8)$ whenever $|y|-D\ge8$. At $s=192$, $y=-176$, $\epsilon=0.001$, the SVD determinant gives $|G|=0.009394234$, leaving margin 0.00028404 after the static term, $8\epsilon$, and the old $10^{-8}$ numerical allowance. This gives the numerical finite-instance witness $D\ge169$. At $s=768$, $y=-700$, $\epsilon=0.00025$, the same calculation gives $D\ge693$, margin 0.00097183. Both retain positive margins with the larger $10^{-11}$ phase cap and its analytic guard. These are range-one, full-space circuit-depth witnesses under the stated numerical allowance, without machine-verified interval enclosures. A modular-oracle query cost would require additional assumptions.

The disk and exact-marginal calculations and the raw maps are reproducible via `scripts/dynamics_candidate.py`; `scripts/plot_candidate_dynamics.py` regenerates the figures, band velocities and window fits; `scripts/check_candidate_phase.py` regenerates the independent phase and depth checks. Tables and raw arrays are in `data/dynamics_*`. The full primary run, including compression of all five signal fields, took 41.5 seconds with one BLAS thread in Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1. A separate `--smoke` run exactly reproduced all 32 overlapping weighted-error rows.

## Algorithms and reproducibility

The numerical inputs are the Bloch Hamiltonian, region masks and integration parameters. All production profiles use the filled-band projector with zero added noise. The saved signed diagnostics allow independent choices of censoring threshold and fitting window. [Algorithm guide and commands](README.md) · [Source](src) · [Executable scripts](scripts) · [Data index and hashes](data/manifest.json)

**1. Build the covariance and measure endpoint weight.** Diagonalize the two-band symbol on the parent mesh. Use the occupied-link plaquette phase for the Chern number. Fourier transform the projector to obtain the common kernel. At fixed tangential momentum restrict the occupied spinor Fourier matrix to the transverse cells. Square the singular values to obtain occupation probabilities. Repeat with the empty spinor for hole probabilities. Sum squared left singular vector components at the core. Save momentum, probabilities, orbital weights and the exact-slice flag. Refine the momentum minimization and compare selected points against 85-digit arithmetic.

**2. Compute one-site CMI.** For each sign and retained width obtain the full-strip two-orbital spectral measure from its momentum fibers. For each radius diagonalize the actual restricted half-diamond covariance. Accumulate the core matrices of the resolvent. Integrate their signed log-determinant differences in panels in log time, then use inverse time and a common-moment cancellation for the infinite upper tail. Save particle and hole contributions, both conditional entropy increments and negative area. Vary order, both parent periods, widths and twists. Separately compute finite-mesh upper and lower bounds from Fourier-transformed full-strip Green columns using occupied and empty spinor SVDs. Check selected cases by eigenvalue interlacing and direct entropies on smaller, multi-site partitions.

**3. Distinguish models and geometries.** Hold parent, buffer and width fixed across masses. Apply numerical and size allowances before taking logarithms. Fit exponential, power, exponential times power and stretched exponential on alternative windows, and predict held-out radii. Record fixed-prefactor grid envelopes. Compute whole-exterior MI using cross-covariance norms and an independent Krylov reduction. Construct pure-parent and disk controls. Store the constituent entropies for dense runs.

**4. Measure chirality and modular response.** Use the lower-band projector on the oriented three-sector disk for the one-particle commutator and a central difference of the flowed entropy. On a separate cylinder form the actual marginal modular phases in each momentum fiber. Evaluate the parity contours by low-rank determinants and a Fourier transform across all targets. Locate the two half-axis maxima and the farthest crossing of each absolute threshold. Store missing crossings as empty fields. Repeat with reflection, the opposite cut, rotated probes, independent particle/hole phases and multiple widths and circumferences.

### Whole-exterior boundary scan

```text
for each parent mass, deformation, period and twist:
    build the lower-band projector P(kx,ky) and its real-space kernel
    for each width W:
        for each ky:
            restrict the parent projector to the W transverse cells
            store its spectrum and two-orbital edge-core weights
        average the full-strip core spectral measures over ky
        for each prescribed graph radius ell:
            X = all retained sites within ell of the core A
            form the actual marginal C_X from the parent kernel
            diagonalize C_X and retain the spectral measure at A
            for H in (particles, holes):
                for each quadrature node t:
                    M_R = sum of full-strip core weights / (t + occupation_H)
                    M_X = sum of buffered core weights / (t + occupation_H)
                    D_H = logdet(M_R) - logdet(M_X)
                integrate signed D_H over small-t panels and the inverse-t tail
            store both sign integrals, their sum, increments and error indicators
            cross-check deep results from the exterior norm of full-strip Green columns
```

Compare identical periods, widths, radii and cores across masses. Compare nested widths on each parent, then vary the parent mesh. Apply resolution flags before estimating slopes, envelopes and held-out errors. The full-strip measure retains every exterior site through tangential translation symmetry. The half-diamond is an actual marginal of the same state. A width with the same local mask can reuse its diagonalization. Compact projected measures are sufficient for the integration and heavy dense eigenvector arrays can be discarded.

| Check | Outcome |
|---|---|
| Baseline and follow-up quick tests | 30 passed, including direct entropy, compact modes, covariance margins, interlacing/resolvent identities, geometry and fermion-contour checks. |
| Source-only recomputation | Eight benchmark comparisons agreed exactly at stored precision in the same environment, including four masses for CMI, matched MI, radius-12 disk commutator and two time slices at all 256 OTOC targets. |
| Past radius-40 discrepancy | The old $96\times144$, $W=44$ result is reproduced at about $7.36\times10^{-11}$ by local resolvent and $7.37\times10^{-11}$ by interlacing. Last digits vary with endpoint treatment. |
| Data processing and purity | Independent dense tripartition tests pass. The complete-buffer reduced-minus-parent CMI stays negative on the production grid. |
| Precision and volume | Separate SVDs, selected 85-digit solves, panel changes, independent parent directions, nested widths, twists and signed tails are archived. Numerical enclosures evaluate analytic inequalities with empirical stability checks. |

The production sweep completed 1,394 of 1,394 planned CMI rows. Of 90 wide-strip points, 71 resolved points had independent mesh checks and 19 were censored. The analysis records 448 fits, 253 slope intervals, 180 primary SVD enclosures and 70 independent driver or mesh refinements. [Sweep validation](data/cmi_validation.json)

The clean partial reproduction copied source into a temporary tree without follow-up datasets. Archived results entered only the final comparison. The analysis and figure driver also completed in the publication checkout. The source-only benchmark replay took about 24 seconds on arm64, CPython 3.9.6, NumPy 2.0.2 and SciPy 1.13.1. Dense local diagonalization dominates the longest runs. A radius-64 half-diamond has 4225 sites and 8450 orbitals. Raw momentum maps and compact spectral measures are archived. Dense eigenvector work arrays can be regenerated. The manifest records measured checkpoint time, largest row time, file sizes and SHA-256 hashes. Row timings reuse some earlier diagonalizations. The optional regulator and Yang's auxiliary-partition scan were omitted to prioritize the noiseless matched profiles. [Recomputation record](data/reproduction_check.json) · [Interlacing checks](data/cmi_interlacing.csv) · [Spectral precision](data/spectral_precision.csv) · [Numerical inventory](data)

## Verdict by representative

The table uses the isotropic model and a one-site boundary core. “Finite” at fixed width covers every core with the prefactor in the theorem. “Infinite” means that even this one site violates every exponential bound in the infinite tangential direction. Width one has finite length for every listed representative. MI is exponentially bounded uniformly in width throughout. The disk value uses radius 12. The displacement is the negative-direction parity ridge at modular time 12 on the standard $W=10$ cylinder.

| Mass | Chern / disk $J$ | Exact endpoint slices | Fixed-width margin | Fixed-width Markov length | Half-plane Markov length | MI | Directed propagation | Main limitation |
|---|---|---|---|---|---|---|---|---|
| −1.8 | +1 / 1.04418 | None | Positive | Finite, proved | Open | Exponential | $y=-10$ | Small bulk gap and short scan |
| −1.5 | +1 / 1.04720 | None | Positive | Finite, proved | Open; rapid decay observed | Exponential | $y=-12$, reverses | Width-uniform small-$t$ bound missing |
| −1.2 | +1 / 1.04720 | None | Positive | Finite, proved | Open | Exponential | $y=-14$ | Short scan |
| −1 | +1 / 1.04720 | $k=0$ | Zero for $W\ge2$ | Infinite for $W\ge2$, proved | Infinite, proved | Exponential | $y=-14$ | Exact CMI exponent open |
| −0.5 | +1 / 1.04717 | $k=\pm\pi/3$ | Zero for $W\ge2$ | Infinite for $W\ge2$, proved | Infinite, proved | Exponential | $y=-8$ | Exponent and growing-disk limit open |

**What would settle the positive two-dimensional question?** For a generic representative such as $m=-1.5$, uniformly bound the small-$t$ integral of the positive **difference** between full and buffered core resolvent log determinants by $C_A e^{-\ell/\xi}$, with a permissible core-size prefactor, across widths and circumferences. The large-$t$ piece already admits such localization. Conversely a core-coupled nonanalytic tangential function, or another nonexponential lower bound, could rule it out. The exceptional models prove that deterministic slices can force slow boundary CMI with the bulk still gapped. The generic model proves that chiral modular propagation and finite fixed-width Markov length coexist. Its uniform half-plane and growing-disk stability remain open.

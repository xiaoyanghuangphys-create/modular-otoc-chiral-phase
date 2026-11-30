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
 S(X)=|X|_{\rm orb}\log2-\sum_{n\ge2,\ n\ {\rm even}}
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
for $0<t<c_1(2\ell+1)^{-p}$. The Schur inequality for the bare resolvent in the obstruction section bounds the particle integrand below by $t^2\|[(t+C_R)^{-1}]_{A,C_\ell}\|_{\rm HS}^2$. The same-edge sites with $|y|>\ell$ lie in that exterior, and the squared norm of each two-orbital block dominates half its squared trace. The inequality passes to infinite volume by strong resolvent convergence on finite target lists and Fatou's lemma, followed by exhaustion. Integrating over this small-$t$ interval proves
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

The minimizing momentum moves off zero between widths 4 and 8. At width 12 the optimum is broad on the scale resolved by the SVD, and the minimizer's last digits vary. For $m=-1.02,W=6,k_y=0$, the independent high-precision calculation yields $4.8711191473863\,10^{-28}$ at both $N_x=96$ and 160. The high-precision results are finite-$N_x$ numbers; selected $N_x$ repeats test discretization. Direct global double-precision diagonalization cannot resolve these occupations by ordinary relative eigenvalue accuracy. We classify SVD probability estimates below $(16\epsilon_{\rm mach}\sqrt{2WN_x})^2$ as unresolved unless the analytic classification proves an exact zero. This scale is a conservative numerical diagnostic and carries no interval-arithmetic guarantee. Individual vector weights inside near-degenerate clusters depend on the numerical basis; sums over the cluster are invariant.

![Separately computed particle and hole minima](../figures/spectral_margins.png)

The upper panels show resolved positive minimum estimates. The lower panel displays exact-zero, resolved and unresolved classifications through $W=64$. In the atomic control all widths have analytic zeros. The data retain every status, mesh and raw probability.

![Momentum resolved particle and hole probabilities](../figures/spectral_momentum.png)

At $W=4$, circles and crosses display the three lowest particle and hole ranks. The vertical dashed lines represent exact zero slices for all three ranks, without assigning any plotting floor.

![Entanglement dispersion and cut localization](../figures/spectral_flow.png)

At $W=16$, warm and cool colors locate modes at the left and right cuts. For $\tau=1$ the left-cut chiral branch rises with $k_y$. Its two-point slope between $k_y=\pm\pi/24$ is $+2.474,+1.989,+2.433$ at $m=-1.5,-1,-0.5$, respectively; reflection changes their signs. Trivial models retain a gap near zero entanglement energy. Coupling between opposite edges can make an avoided crossing at finite width. The plotted color is the difference in probabilities on the first and last physical sites, not a full-edge localization length.

![Local endpoint measure at boundary and interior cells](../figures/spectral_core.png)

The local particle measure is $\mu_A^+(I)=\int (dk/2\pi)\operatorname{tr}_A{\bf1}_I(C_W(k))$, with analogous $\mu_A^-$ for holes. Each has total mass two. The empirical measures include both sectors, microscopic boundary/near-boundary/central/opposite sites and two tangential quadratures. At $W=16$, threshold $10^{-18}$, half-grid twist, the boundary/interior particle weights are $(1.21\,10^{-7},0.900)$ at $m=-1.5$, $(6.69\,10^{-7},0.937)$ at $m=-1$, $(1.62\,10^{-6},0.877)$ at $m=-0.5$, and $(7.70\,10^{-8},0.915)$ at $m=2.5$. Deep near-deterministic modes can carry order-one weight at the center while giving much smaller weight at the edge. At threshold $10^{-9}$ for $m=-0.5,W=16$, moving the tangential grid half a step changes the boundary weight from $0.01560$ to $0.00517$, illustrating sensitivity to the quadrature near the exceptional momentum. The finite-mesh atom at the sampled exact slice has weight proportional to $1/N_y$ at fixed $W$ and vanishes in the continuum. Appended design points are omitted from all measure integrals. These spectral weights alone do not determine the buffered CMI.

Each supplementary atlas row shows resolved positive minima versus width, the three lowest particle/hole branches at $W=4$, the entanglement spectrum at $W=16$, and the boundary/central endpoint weights at $W=16$. Teal and ochre identify boundary and center in the last column; solid circles and dotted crosses distinguish particles and holes. [Primary masses](../figures/spectral_atlas_chiral.png) · [Fine mass scan](../figures/spectral_atlas_fine.png) · [Trivial controls](../figures/spectral_atlas_trivial.png) · [Deformations](../figures/spectral_atlas_deformed.png) · [Reflected models](../figures/spectral_atlas_reflected.png).

Recreate the atlas from the follow-up directory with the following commands. The precision script requires mpmath. The raw arrays, cumulative measures, minima, independent refinements and high-precision values are stored in the corresponding spectral files under the data directory.

    python3 scripts/run_spectral.py
    python3 scripts/refine_spectral.py
    python3 scripts/check_spectral_precision.py
    python3 scripts/plot_spectral.py
    python3 -m pytest -q tests/test_strip_spectrum.py

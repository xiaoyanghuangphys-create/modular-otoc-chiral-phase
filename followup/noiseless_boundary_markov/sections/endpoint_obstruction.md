## An obstruction from a local function of the covariance

**Theorem (noiseless exceptional slices).** For the isotropic, gapped QWZ model with an isolated slice $m+\cos k_*=0$, the whole-exterior CMI of one two-orbital site on the straight boundary admits no exponential upper bound in its graph buffer radius in the infinite half-plane. The same conclusion holds on every tangentially infinite strip of width $W\ge2$. This includes the quadratic touch at $m=-1$ and both simple zero slices at $m=-0.5$. The statement tests an individual fixed core. It rules out any property requiring such a bound for every fixed core. The argument on the half-plane uses its own infinite-dimensional operator.

### From a conditional entropy to boundary Fourier coefficients

Write $X=AB_\ell$, $O=R\setminus X$ and $T=C_R$ for the moment. In finite volume let $G=(t+T)^{-1}$, $M_R=G_{AA}$, and $M_X=[(t+T_X)^{-1}]_{AA}$. The inverse principal-minor identity gives
$$
 M_R-M_X=G_{AO}G_{OO}^{-1}G_{OA}\succeq t G_{AO}G_{OA}.
$$
The positive path $M_u=(1-u)M_X+uM_R$ obeys $M_u\preceq I/t$. Integrating $\operatorname{tr} M_u^{-1}(M_R-M_X)$ yields
$$
  D^+_\ell(t)=\log\det M_R-\log\det M_X\ \ge\ t^2\|G_{AO}\|_{\rm HS}^2 .
$$
The hole contribution obeys the same inequality with $T=I-C_R$. The CMI is the integral of the two positive log-determinant differences. For example, Jacobi's identity gives $\det M_X=\det(t+T_{X\setminus A})/\det(t+T_X)$. In the conditional entropy difference, integrating these log ratios for the particle and hole reproduces $-x\log x-(1-x)\log(1-x)$; common terms at infinity cancel.

Put $f(0)=0$, $f(x)=x\log(1+1/x)$ for $x>0$. This bounded continuous function equals $\int_0^1 x/(x+t)\,dt$. On the off-diagonal block, the identity term vanishes. Cauchy–Schwarz in the unit-length integration interval proves the exact bound
$$
 \boxed{\ \eta_\ell\ \ge\ \|f(C_R)_{AO}\|_{\rm HS}^2+
      \|f(I-C_R)_{AO}\|_{\rm HS}^2.\ }
$$
Using the two squared norms separately preserves their positivity. The proof allows deterministic occupations.

For an increasing finite exhaustion of a fixed infinite marginal, hold $X$ fixed and enlarge the exterior. Strong subadditivity and the chain rule make its CMI increase to a finite limit bounded by $2\log d_A$. The zero-padded compressions of $T$ converge strongly and have norm at most one. Polynomial approximation on $[0,1]$ gives strong convergence of $f(T_n)$ to $f(T)$ (and likewise for compressed holes). Apply the finite bound to any finite list of exterior targets, take the exhaustion limit, then take the supremum over the lists. Thus the bound holds on a tangentially infinite strip and on an infinite half-plane.

Write $C(k)$ for the tangential momentum fiber in either geometry and $P_A$ for its rank-two projection at transverse site zero. Define $F(k)=\operatorname{tr}[P_A f(C(k))P_A]$. Its Fourier coefficient at $y$ is the trace of the corresponding real-space block on the same edge. For $|y|>\ell$,
$$
 |\widehat F(y)|\le\sqrt{2}\,\|f(C_R)_{A,(0,y)}\|_{\rm HS}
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

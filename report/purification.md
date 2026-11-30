# A computable uniform static correction for a parity target

This section derives a static bound for the actual Gaussian state used in the simulations. The target $B$ is the parity of a single orbital, and the tested operator $X$ may be **any** Hermitian parity-preserving contraction outside a graph ball around $B$. In particular $X$ can change particle number, be highly non-Gaussian, and act on many disconnected sites. This choice covers the Heisenberg image of the source under every parity-preserving circuit in the depth question. The bound uses a Gaussian computation on the state and the fixed target, with no hypothesis about an optimizing exterior observable. The derivation here does not assert priority.

## From a fourth moment to a local approximation to a purification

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

## One occupied orbital rotation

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
\chi_{\rm tail}(g)=4q|\theta|\left(\|(I-P_g)A\|+\|(I-P_g)D\|\right).
$$

We take the smallest of $2q$, the overlap bound and the tail bound. Each previously computed smaller-radius bound also holds at larger $g$, so the running minimum is valid. The overlap-based computation adds $10^{-12}$ inside the square root to cover observed floating-point cancellation. The tail calculation adds $10^{-12}$ to the sum of norms. These numerical allowances have independent ED and tail-norm checks. They are not formal interval arithmetic.

There is also a qualitative thermodynamic conclusion. For uniformly gapped finite-range parent Hamiltonians the occupied projector is uniformly exponentially local, as follows here by analytic continuation of the gapped Bloch projector to a fixed momentum strip. Its compression to $R$ remains uniformly approximable in operator norm by finite-range matrices. The entries of $A,D$ before division by $\sqrt\nu$ are $C^{3/4}(1-C)^{1/4}u$ and $C^{1/4}(1-C)^{3/4}u$, up to signs. Both scalar functions are continuous on $[0,1]$. Approximate each uniformly by a polynomial of fixed degree, and approximate $C$ by a bounded finite-range matrix in each polynomial. The resulting orbitals have finite support with norm errors tending to zero uniformly in system size. The factor $q|\theta|/\sqrt\nu$ is bounded because $|\theta|\le\pi |\sin\theta|/2$ and $|\sin\theta|=2\nu/\sqrt q$. This proves a uniformly vanishing static tail for this target in the gapped free model, including $p=0$. It does not supply a measured exponential rate for the thermodynamic tail. The CMI decay assumption for the boundary remains a separate question.

## Finite spectral precision in the signal

For the moving rank-one parity, exact and capped modular phases differ only in the treated tail of the numerical covariance spectrum. Put $d=\sqrt{C(1-C)}$ and $w=u^\dagger d u$. The two evolved parities have the same one-point mean. Gaussian contraction of their bilinear difference gives a particularly simple weighted norm,

$$
E_{\rm phase}^2=8\left[w^2-|u_{\rm true}^\dagger d u_{\rm cap}|^2\right].
$$

The total weight $a_t=\sum_{\min(e,1-e)<\mathrm{cut}}\sqrt{e(1-e)}\,|u_e|^2$ bounds the unresolved contribution regardless of phase. The inner product magnitude is at least $\max(0,w-2a_t)$. Consequently $2\sqrt{8[w^2-\max(0,w-2a_t)^2]}$ bounds the four-point error. Both flows commute with the state and preserve $Q$ exactly, so the same number bounds the connected error. Deterministic modes have zero weight. The support compression of the moving operator is independent of the finite self-adjoint choice on the many-body kernel. We quote the full operator-norm task with $K=0$ on the kernel as a definite extension. The regulated obstruction holds for any choice preserving the support.

On the $m=-1$, $W=10$, $L_y=4096$ cylinder the default $10^{-11}$ cap gives a guard of 0.00051725 including an additional $10^{-8}$ numerical allowance. On every investigated $p>0$ state with $p<1$, the eigenvalues are bounded between $p/2$ and $1-p/2$, the cap is inactive, and the allowance is $10^{-8}$. The guard is an analytic bound conditional on the supplied numerical covariance and its spectral decomposition. Floating-point errors in constructing the covariance have independent precision, reversal and Fock-space checks.

## Ordinary geometric depth on finite cylinders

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

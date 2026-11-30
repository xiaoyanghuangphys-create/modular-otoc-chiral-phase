# An observable version of Theorem 3 for growing regions

## A dimension-independent flow comparison

Let $\rho=\rho_{ABC}$ be a finite-dimensional density matrix, $O$ a bounded operator supported on $A$, $\eta=I(A:C\mid B)$ in nats, and $\alpha_s^\omega(O)=\omega^{-is}O\omega^{is}$. Define

$$E_\rho(O,s)=\left\|\rho^{1/4}
          \left[\alpha_s^\rho(O)-\alpha_s^{\rho_{AB}}(O)\right]\rho^{1/4}\right\|_2 .$$

The source is the supplied 14-page note *Conditional mutual information, modular commutators, and a state-weighted modular light cone* (25 September 2026), SHA-256 $\,\texttt{823d1eb9f58addcb4590bb909fa6795b101378bf1b1c496ca1488d9a75cb989a}$. Its Theorem 3, Eqs. (2.12)–(2.14), uses $d_*=\min(\dim A,\dim C)$ and gives $E_\rho\le\|O\|_\infty R_{d_*}(s,\eta)$, where

$$
R_d(s,x)=\min\{2,2\sqrt{2}\sqrt{\kappa(s)q_d(x)}\},\quad
\kappa(s)=\sinh(\pi |s|)/\pi,\quad
q_d(x)=\sqrt{x}\,[2+\sqrt{2\log(4d/x)}],\quad q_d(0)=0 .
$$

For faithful states the proof approximates $\rho^{is}$ by the ordered product $\rho_{BC}^{is}\rho_B^{-is}\rho_{AB}^{is}$ in a right-weighted Hilbert–Schmidt norm. Its conjugation on $O$ agrees with the actual $AB$ flow. Lemma 7 gives the extra square root for the observable comparison. Section 7 extends Eq. (2.14) to singular states with the support convention. Theorem 2 concerns the distinct quantity $i\operatorname{Tr}\rho[K_{AB},K_{BC}]$. [Repository source audit](../../report/sources.md)

**Corollary derived here.** For arbitrary $A,B,C,O$ as above,

$$
\boxed{E_\rho(O,s)\le\|O\|_\infty R_2(s,\min\{\eta,2\log2\}).}
$$

The subscript 2 is the dimension of a single auxiliary qubit. The comparison holds with the original state, supports and modular generators in its conclusion. The proof requires neither a tensor-product structure within the original $A$ nor Hermiticity of $O$.

**Proof.** Normalize $\|O\|_\infty\le1$ and append a maximally mixed qubit $J$ to $A$. In the two-dimensional ancilla block notation put
$$\omega=I_J/2\otimes\rho,\qquad
\widehat O=\begin{pmatrix}0&O\\O^\dagger&0\end{pmatrix}.$$
The two flows on the extended system act blockwise. The $2^{-1/4}$ weights from $J$ on the left and right give $E_\omega(\widehat O,s)^2=(E_\rho(O,s)^2+E_\rho(O^\dagger,s)^2)/2=E_\rho(O,s)^2$. Adding this independent ancilla also leaves $I(JA:C\mid B)=\eta$.

Extend the partial isometry in the polar decomposition to a unitary $V$ on $A$. Then $O=(U_++U_-)/2$ with
$$ U_\pm=V\left(|O|\pm i\sqrt{I-|O|^2}\right) $$
unitary. Each $\widehat U_\pm$ is a Hermitian unitary on $JA$ with equal $+1$ and $-1$ multiplicities. For each sign separately there is a factorization $JA=a\otimes a'$ with $\dim a=2$ such that $\widehat U_\pm=Z_a\otimes I_{a'}$. Explicitly, the change of basis with block columns $(U_\pm,I)^T/\sqrt2$ and $(U_\pm,-I)^T/\sqrt2$ diagonalizes it. Apply the note to the tripartition $a\mid(a'B)\mid C$. Its full state and its comparison marginal on $aa'B=JAB$ are precisely the extended ones in the preceding paragraph. The conditional chain rule gives
$$
I(a:C\mid a'B)=I(JA:C\mid B)-I(a':C\mid B)
\le\min(\eta,2\log2).
$$
The last dimension bound is the usual $I(a:C\mid D)\le2\log\dim a$. If $x\in(0,2\log2]$ and $z=\sqrt{2\log(8/x)}$, then $q'_2(x)=(1+z/2-1/z)/\sqrt{x}>0$ because $z>1$. The source estimate in each factorization therefore gives the same ceiling $R_2$. Taking the average and using the triangle inequality for the linear difference of flows proves the display. For singular states, apply the source's extended observable inequality in each factorization, or regularize $\rho$ by adding an arbitrarily small maximally mixed component and use Section 7. All auxiliary basis changes occur inside $JA$. The resulting statement applies to even fermion observables with the physical cells grouped into tensor factors. These mathematical changes of basis carry no locality or implementation claim. $\square$

This argument uses linearity in the probe. It proves an observable comparison. The global cocycle and the modular commutator in Theorem 2 have no such probe decomposition. In particular the corollary supplies neither a full-space operator-norm estimate nor a formula for chiral central charge.

## Time and normalization

The direct source dimension for equal ends is $d_*=2^{2W\ell}$. If $\eta_\ell\le C\ell^{-p}$, using that dimension gives the scale $\kappa(s)^{1/2}\ell^{(1-p)/4}$ at fixed $W$ for $p>1$. The qubit corollary gives the stronger scale
$$\frac{E_\rho}{\|O\|_\infty}
=O\!\left(\kappa(s)^{1/2}\ell^{-p/4}(1+\log\ell)^{1/4}\right)
$$
for every $p>0$. Every fixed $s$ works whenever $\eta_\ell\to0$, including decay slower than a power. With the stated power envelope, the bound still vanishes for $|s|\le[p/(2\pi)-\epsilon]\log\ell$ with a positive time coefficient and any fixed $\epsilon>0$. For $\eta_\ell\le C\ell^a e^{-\mu k\ell}$ the bound is $O(\ell^{(a+1)/4}e^{-(\mu k\ell-2\pi|s|)/4})$ for large $\ell$. The corresponding ballistic window has $2\pi|s|/\ell<\mu k$ with a fixed margin. Outside these windows, the comparison often reaches its trivial cap. This says nothing about the actual signal there. The powers inferred from previous finite-size data are empirical inputs for the power-law estimate. [Growing-interval entropies and tested regimes](../growing_interval_cmi/report.md)

For the $W=2,m=-0.5,k=1$ measured *finite-ABC* CMI, examples of the two ceilings per unit probe norm are:

| $\ell$ | $s$ | Source dimension $2^{4\ell}$ | Qubit refinement |
|---:|---:|---:|---:|
| 32 | 1 | 0.41387 | 0.28760 |
| 128 | 1 | 0.13974 | 0.07657 |
| 256 | 0.25 | 0.02246 | 0.01075 |
| 256 | 1 | 0.08190 | 0.03920 |
| 256 | $\log(256)/(4\pi)$ | 0.03300 | 0.01580 |
| 256 | 256 | 2 | 2 |

These are evaluations of upper bounds using the archived CMI point values. In a separate dense $8\otimes2\otimes4$ test with a nonnormal random end probe, the two ancillary implementations reproduce the original error under Hermitian dilation to $1.3\times10^{-17}$ absolute difference. The code also checks the two refined CMIs and the reflection comparison at both mixing strengths. Run `python3 theorem_checks.py` from this directory to regenerate these tables. [Code](theorem_checks.py) · [Time and size scan](data/theorem_ceilings.csv) · [Finite-state check](data/theorem_instance.csv)

## Which state generates the flow?

For the marginal $\rho_{ABC}$ on a finite consecutive block of lengths $\ell,b=k\ell,\ell$, the contiguous CMI above is exactly the input. For evolution on the **entire strip**, the comparison localizes the dynamics to the core plus a collar, and the rightmost subsystem in the theorem must include the complete exterior of that collar. The finite-ABC numerical ceilings in the table do not give ceilings for this second evolution.

There is a uniform way to handle the complete exterior for the present fixed-$W$ state. Write $S(n)=ns+f(n)$ for the physical strip interval entropy. At fixed $W$, $f(n)$ increases to a finite $e$. Take a contiguous core of any length $a$, collars of length $r$ on either side, and left and right exteriors of lengths $L,R$ in a finite contiguous restriction of the infinite plane strip. Let $M_{\rm full}$ be the ordinary MI between the two wings of lengths $L+r,R+r$, separated by the core, and $M_{\rm collars}$ the MI between just the two collars. Data processing gives $M_{\rm full}\ge M_{\rm collars}$. Entropy bookkeeping yields
$$
\begin{aligned}
\eta_{\rm ext}
={}&f(a+2r)-f(L+R+a+2r)\\
&+f(L+r)+f(R+r)-2f(r)-M_{\rm full}+M_{\rm collars}\\
\le{}&2[e-f(r)].
\end{aligned}
$$
If a collar terminates at the end of the chosen finite restriction, its exterior is empty. Its increment $f(L+r)-f(r)$ is exactly zero with $r$ replaced by the actual shorter collar length. Thus the estimate holds uniformly over enclosing intervals. For $d(j)=2S(j+1)-S(j)-S(j+2)$, $e-f(r)=\sum_{j\ge r}(j-r+1)d(j)$ by telescoping positive terms. An envelope $d(j)=O(j^{-p-2})$ gives $e-f(r)=O(r^{-p})$. The limit $e-f(r)\to0$ already follows from the fixed-width result without a fitted power. A finite periodic cylinder requires its own finite-state CMI for a literal finite-cylinder bound. [Entropy excess argument](../growing_interval_cmi/theory.md)

## From the flow estimate to a quarter-regulated four-point function

For bounded Hermitian probes $X,Y$, write $D_X=\rho^{1/4}X\rho^{1/4}$. The contour has four equal imaginary-time steps,
$$
F_\rho(X,Y)=\operatorname{Tr}\!\left[\rho^{1/4}X\rho^{1/4}Y\rho^{1/4}X\rho^{1/4}Y\right]=\operatorname{Tr}(D_XYD_XY).
$$
Set $Q_\rho(X)=\operatorname{Tr}(D_X^2)$ and $G_\rho(X,Y)=F_\rho(X,Y)-Q_\rho(X)Q_\rho(Y)$. For contractions $X,X',Y$, two applications of Hilbert–Schmidt Cauchy–Schwarz give $|F(X,Y)-F(X',Y)|\le2\|D_{X-X'}\|_2$ and $|G(X,Y)-G(X',Y)|\le4\|D_{X-X'}\|_2$. Consequently Theorem 3 controls the replacement of the flowing probe in the OTOC. Even commuting probes can have a connected regulated four-point expectation in a correlated state. A bound on the static contribution is needed as well.

For example, with $b=k\ell$ use collars of length $r=\lfloor b/4\rfloor$ to localize the initial probe's flow, trimming unavailable sites at a finite endpoint. The support $S$ of the resulting probe and the target $T$ remain separated by at least $b-r$ sites. Enlarge each of $S,T$ by another $h=\lfloor b/8\rfloor$ sites on either side where available, giving disjoint $R_1,R_2$. Their separation goes to infinity. Let $e_1,e_2$ be the complete-exterior CMIs for the second pair of collars and $m=I(R_1:R_2)$. The repository's polarization and product-state estimate for all Hermitian contractions supported in $S,T$ is
$$ H=\min\{2,96(e_1+e_2)^{1/8}+4(2m)^{1/8}+6(e_1^{1/4}+e_2^{1/4})\}. $$
Here $e_i\le2[e-f(h)]$. The physical strip covariance decays exponentially in longitudinal displacement uniformly for fixed $W$. The Gaussian MI trace estimate for two disjoint intervals gives $m\le C_W e^{-c_W (b-r-2h)}$ regardless of their lengths. Combining these results gives
$$
|G_\rho(X_s,Y)|\le\min\{2,\ 4R_2(s,\min(2[e-f(r)],2\log2))+H\}.
$$
The finite-interval ceilings also bound the infinite-strip contour. At each fixed $\ell,s$, exhaust the strip by finite intervals. Their one-particle covariance compressions $P_n C P_n$, extended by $\tfrac12(I-P_n)$, converge strongly to $C$. Expand each probe in finitely many fermionic monomials and apply Wick's rule along the contour. Contractions within one insertion involve $C$ or $1-C$. Between distinct insertions at imaginary-time separation $0<a<1$, the scalar multiplier is of the form $\lambda^a(1-\lambda)^{1-a}\exp[it\log(\lambda/(1-\lambda))]$ or its particle–hole counterpart, with $t$ the signed real-time difference. These functions extend continuously by zero at both endpoints, also for the half-KMS factors. Continuous functional calculus for uniformly bounded strongly convergent operators thus gives convergence of each contraction and of $G$. This argument takes the interval limit at each probe size before sending $\ell$ to infinity.

Consequently for any two sequences of **even Hermitian operator-norm contractions** on the fermionic end intervals, the raw connected regulated OTOC at fixed modular time tends to zero. This includes end operators extending over all $\ell$ cells. The estimate permits a signal at $s$ proportional to $\ell$ for the measured algebraic tails. [Static four-point bound and polarization proof](../../report/theory.md) · [Uniform separated-interval MI estimate](../width_first_cmi/theory.md)

For arbitrary Hermitian $X,Y$, multiply the contraction ceiling by $\|X\|_\infty^2\|Y\|_\infty^2$. Dividing a four-point function by its two half-KMS autocorrelations therefore incurs the factor $\|X\|_\infty^2\|Y\|_\infty^2/[Q_\rho(X)Q_\rho(Y)]$ whenever the denominator is positive. Modularity preserves the half-KMS norm of the exactly evolved probe. Sums of local densities can have operator norm of order $\ell$ and half-KMS variance of order $\ell$; in that case the two-probe factor has order $\ell^2$. A stress-tensor four-point extracted from a fluctuation-normalized, rescaled cumulant requires its own dynamical calculation. The theorem supplies a locality error and the raw fixed-time conclusion, with no central-charge coefficient.

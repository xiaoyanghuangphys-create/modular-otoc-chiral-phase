# When does the growing-interval CMI vanish?

## Geometry and order of limits

Start with the filled lower band of the infinite-plane Qi–Wu–Zhang Hamiltonian

$$
H(k_x,k_y)=\sin k_x\,\sigma_x+\sin k_y\,\sigma_y+
(m+\cos k_x+\cos k_y)\sigma_z .
$$

Trace down to $W$ neighboring rows in $x$. A column in the resulting chain has $2W$ fermion modes. Take consecutive intervals $A,B,C$ in $y$ of lengths $\ell,b=k\ell,\ell$ and trace out everything else. All entropies use natural logarithms. The parent is a gapped insulator at every mass tested. The parent thermodynamic limit precedes the longitudinal scaling limit at each fixed $W$. Taking a marginal on the same $W$ rows after first tracing to a half-plane gives exactly the same state, by composition of partial traces. Taking $W$ to infinity *within* $A,B,C$ gives a different observable.

## Chen and Grover's criterion

Let $S(n)$ be the strip entropy of $n$ consecutive columns, with $S(0)=0$. Translation invariance gives two exact identities,

$$
\begin{aligned}
d(n)&=2S(n+1)-S(n)-S(n+2)=I(A_1:C_1\mid B_n),\\
I_\ell(k)&=2S(b+\ell)-S(b)-S(b+2\ell)
=\sum_{i,j=0}^{\ell-1}d(b+i+j).
\end{aligned}
$$

Here the last term in the first line denotes the conditional mutual information of two single columns separated by $n$ conditioning columns. The last equality is telescoping and strong subadditivity gives $d(n)\ge0$.

Chen and Grover define a spatially Markovian fixed point by vanishing CMI as the lattice cutoff goes to zero with physical lengths held fixed. In lattice units this sends both $\ell$ and $b$ to infinity at fixed ratio. Their Eq. 1 uses the additional expansion $b\gg \ell$ and sufficient smoothness of the entropy curvature on that window. With unit lattice spacing it gives $I_\ell(k)\simeq k^{-2}g(k\ell)$. The scaling function can depend on the state. For $g(x)\sim x^{-\delta}$, the fixed-endpoint buffer exponent is $2+\delta$. The exponent of the growing-interval CMI at fixed large $k$ is $\delta$. Thus any $\delta>0$ suffices. The exact sum above also works at $k=1,2$. [Chen and Grover, Eq. 1 and the example in Appendix C.2](https://arxiv.org/html/2610.11235v1)

If $d(n)\sim c n^{-(2+p)}$ with $p>0$, its Riemann sum gives

$$
I_\ell(k)\sim D\,\ell^{-p}H_p(k),\qquad
H_p(k)=k^{-p}+(k+2)^{-p}-2(k+1)^{-p},\qquad
D=\frac{c}{p(p+1)}.
$$

The same finite-$k$ shape follows directly from $S(n)=s n+e-D n^{-p}+o(n^{-p})$. In particular $H_p(k)\sim p(p+1)k^{-(p+2)}$ at large $k$. At the borderline $d(n)\sim c/n^2$, the sum approaches the nonzero constant $c\log[(k+1)^2/(k(k+2))]$. An exponential $d(n)$ gives exponential suppression in $b$ at each fixed positive $k$. A Taylor expansion across $\ell$ is unnecessary and can be inaccurate for an exponential.

Newsom and Levin exhibit a mixed Gaussian chain with a quadratic occupation zero and an interval entropy correction $-D/n^2$. Their example yields a vanishing growing-interval CMI alongside an infinite exponential Markov length. The fourth- and eighth-order contacts in this QWZ study motivated sharper power predictions. Transferring the exponent from one Hamiltonian to another requires testing. [Newsom and Levin, Eqs. 13–16](https://arxiv.org/html/2610.12929v3) · [QWZ strip contact calculation](../noiseless_boundary_markov/sections/spectral.md)

## A fixed-width argument for the limit

For this gapped free-fermion parent one can show that $I_\ell(k)\to0$ at every fixed finite $W$ and every fixed $k>0$. This part does not require extrapolating a fitted exponent.

**1. Purify the strip into another one-dimensional chain.** Its $2W\times 2W$ tangential correlation symbol $C(q)$ is periodic, Hermitian and real analytic. These properties follow by integrating the gapped parent projector against the finitely many required transverse Fourier harmonics. A pure doubled-chain projector with this physical marginal is

$$
P(q)=
\begin{pmatrix}
C(q)&[C(q)(1-C(q))]^{1/2}\\
[C(q)(1-C(q))]^{1/2}&1-C(q)
\end{pmatrix}.
$$

Locally in one real parameter, the eigenvalues and an orthonormal eigenbasis of an analytic Hermitian matrix can be chosen real analytic (Rellich's theorem). Each isolated occupation contact with 0 or 1 has an even order, by positivity. The scalar square root consequently has the local form $|q-q_*|^r$ times an analytic function at a contact of order $2r$. A branch identically equal to an endpoint contributes zero to the square root. On the compact momentum circle there are finitely many patches. The entries of $P$ are continuous and piecewise analytic with bounded one-sided derivatives and integrable second derivatives on the pieces. Two integrations by parts then give $\|P_j\|\le K_W/(1+|j|)^2$. At degenerate bands in the interior, the matrix square root is analytic by functional calculus. [Rellich’s theorem, as stated by Kriegl and Michor](https://www.mat.univie.ac.at/~michor/perturb.pdf)

**2. Bound the entanglement across an interval boundary in the purification.** For $1/2<\alpha<1$ there is a finite $K_\alpha$ with binary entropy $h(t)\le K_\alpha[t(1-t)]^\alpha$. For any interval $J$ of the purified chain, projector purity gives $P_J(1-P_J)=P_{J\bar J}P_{\bar J J}$. Concavity bounds the trace of its $\alpha$ power by the sum of the $\alpha$ powers of its diagonal entries. Applying $(\sum_i u_i)^\alpha\le\sum_i u_i^\alpha$ to each diagonal entry bounds the entropy by $K_\alpha\sum_{u\in J,v\notin J}|P_{uv}|^{2\alpha}$, with orbital indices included. At each separation $j\ge1$, at most $2j$ column pairs cross the ends of $J$. The resulting series $\sum_{j\ge1}j(1+j)^{-4\alpha}$ converges. This is a length-independent interval entropy bound in the purification; its constant can depend on $W$.

**3. The physical interval entropy has a convergent excess.** Data processing under discarding the ancillas bounds the mutual information of two adjacent physical intervals of length $n$ by the mutual information of the corresponding purified intervals. The latter is at most twice their individual entropy bound. Hence $0\le 2S(n)-S(2n)\le M_W$. Strong subadditivity makes $S(n+1)-S(n)$ nonincreasing, and its limit is the entropy density $s=\lim S(n)/n$. Thus $f(n)=S(n)-sn$ is nondecreasing. The identity

$$
S(n)-2^{-j}S(2^j n)=
\sum_{h=0}^{j-1}2^{-(h+1)}
\big[2S(2^h n)-S(2^{h+1}n)\big]
$$

gives $0\le f(n)\le M_W$ upon letting $j$ grow. Consequently $f(n)\to e_W$. In the exact CMI expression the linear term cancels, and the constant cancels as all three arguments grow. This proves the claim. The argument also gives $I(A:C\mid B)\le e_W-f(b)$ for equal ends of any length, by monotonicity of $f$. At a fixed buffer $b$, sending both end lengths to infinity attains that upper bound. It therefore tends to zero with $b$ even when the end lengths are unrestricted. There is a direct connection to the exponent criterion. Set $u_n=S(n+1)-S(n)$. Then $u_n-s=\sum_{j=n}^\infty d(j)$. Summing over $n$ and interchanging the nonnegative terms gives the exact sum rule

$$e_W=\sum_{j=0}^\infty (j+1)d(j)<\infty.$$

A pure positive-amplitude power $d(j)\sim c j^{-\eta}$ therefore requires $\eta>2$. The sum rule also permits logarithmic corrections and oscillatory tails. Its constants depend on the strip width.

When the continuous strip occupation bands stay strictly inside $(0,1)$, the earlier fixed-width estimate gives $I_\ell(k)\le C_W(2W\ell)\exp[-(k\ell+1)/\xi_W]$. This sharper bound covers each one-row strip and the regular isotropic $m=-1.5$ case here. [Spectral margin and trace bound](../noiseless_boundary_markov/sections/spectral.md)

For a geometrical interpretation, approximate recovery of $ABC$ from $AB$ by a channel acting only on $B$ follows from the Fawzi–Renner inequality. In nats the optimal root fidelity is at least $\exp(-I_\ell(k)/2)$. The conclusion concerns the strip marginal of this free model; a pure propagating edge theory and an interacting boundary density matrix require their own analysis. [Fawzi and Renner](https://arxiv.org/abs/1410.0664)

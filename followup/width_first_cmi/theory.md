# Width-first limit for three full-depth rectangles

## Geometry

The state is the filled lower band of the isotropic infinite-plane QWZ Hamiltonian $H=\sin q\,\sigma_x+\sin y\,\sigma_y+(m+\cos q+\cos y)\sigma_z$. Here $q$ is normal momentum and $y$ denotes tangential momentum. Restrict to $W$ consecutive normal rows. Take adjacent rectangles spanning all those rows, with tangential lengths $\ell,b,\ell$ and $b=k\ell$. Keep $\ell,b$ finite when increasing $W$. With natural logarithms and rectangular entropy $S_W(n)$ the observable is

$$I_W(\ell,b)=2S_W(b+\ell)-S_W(b)-S_W(b+2\ell).$$

This geometry extends the entire interface between neighboring regions as $W$ grows. The earlier one-cell half-plane CMI has a fixed boundary core and different conditioning regions. [Earlier geometry](../half_plane_otoc/report.md)

## Leading term and its strict sign

Fourier transform in the infinite normal direction. Let $T_n(q)$ be the $2n$-dimensional covariance on $n$ consecutive tangential sites of the one-dimensional fiber at $q$, and $h(x)=-x\log x-(1-x)\log(1-x)$. Then

$$s(n)=\lim_{W\to\infty}\frac{S_W(n)}W
=\int_{-\pi}^{\pi}\frac{dq}{2\pi}\operatorname{tr}h(T_n(q)).$$

For fixed $n$, the finite rectangle is a block Toeplitz section in its normal coordinate. For a trigonometric-polynomial symbol and a polynomial function of this section, the normalized trace tends to the integrated symbol trace. Only a bounded number of rows near the ends can change each fixed-degree product. Uniform Fourier approximation of the smooth symbol and polynomial approximation of the continuous $h$ on $[0,1]$ give the entropy formula. Both truncation errors can be controlled with $n$ fixed. [Gaussian entropy formula](https://arxiv.org/abs/cond-mat/0212631) · [Dimensional reduction for two-dimensional free systems](https://arxiv.org/abs/2003.11453)

Consequently $I_W/W\to\gamma(\ell,b)$, the transverse average of the one-dimensional fiber CMI. Strong subadditivity makes every fiber integrand nonnegative. Strict positivity follows as well for the three gapped QWZ masses studied here and for *every* finite $\ell,b$. The following constructive argument rules out an exact zero when direct entropy subtraction falls below its precision floor.

1. Write $d_q(j)=2S_q(j+1)-S_q(j)-S_q(j+2)$ for the elementary CMI with a $j$-site buffer. The fiber CMI is exactly $\sum_{u,v=0}^{\ell-1}d_q(b+u+v)$.
2. Let $R_r(q)$ be the tangential covariance at lag $r=j+1$. In the entropy log-determinant representation, separate the particle and hole channels and add $tI$ to the respective covariances. Conditioning the two endpoints on the middle gives off-diagonal block $\Delta(t)=R_r-Q_{AB}(Q_B+tI)^{-1}Q_{BC}$ in the particle channel. The hole channel has $-R_r$ as its direct term. Every off-diagonal block of a covariance $0\le Q\le1$ has norm at most $1/2$ by subtracting $I/2$. Thus $\|\Delta(t)\|\ge L-1/(4t)$ whenever $\|R_r\|\ge L$. Both endpoint conditional variance matrices have norm at most $1+t$. Their normalized cross-covariance $K$ satisfies $\|K\|\ge\|\Delta\|/(1+t)$. The nonnegative log-determinant integrand per channel is $-\log\det(1-KK^\dagger)\ge\|K\|^2$. Integrating from $1/(2L)$ to infinity and adding both channels gives $d_q(j)\ge L^3/(1+2L)$. [Positive integrand derivation](../growing_interval_cmi/methods_positive.md)
3. Put $a=m+\cos q$, $C=1+\sin^2 q+a^2$, $D=(C+\sqrt{C^2-4a^2})/2$ and $\rho=a/D$. The squared band energy is $D(1+\rho e^{iy})(1+\rho e^{-iy})$, with $|\rho|<1$ by the parent gap. Define $c_s=\binom{2s}{s}/4^s$. The magnitude of the $r$th Fourier coefficient of the inverse energy is
   $$D^{-1/2}|\rho|^r\sum_{s\ge0}c_sc_{s+r}\rho^{2s}.$$
   Taking the $\sigma_x$ component of $R_r$ and retaining the first summand yields $L=|\sin q|\,c_r|\rho|^r/(2\sqrt D)$. This is positive whenever $\sin q\ne0$ and $a\ne0$. These exceptions have zero transverse measure. For the additional $a_x=0.7$ deformation, replace each normal hopping factor $\sin q$ in this calculation by $a_x\sin q$. The same factorization and strict-positivity conclusion hold.

The [lower-bound calculation](lower_bound.py) evaluates a conservative version in log space. It partitions $[0,\pi]$ into equal panels, uses minima of $|\sin q|,|a|$ and an upper bound on $D$ per panel, and sums the triangularly weighted bounds for the growing intervals. The lower-bound formula is analytic. The tabulated logarithms use ordinary floating point and are rounded approximations. [Lower bounds through $\ell=256$](data/lower_bound.csv)

## The two orders of limits

At each finite $n$, exchange the coordinate roles in the fixed-width entropy-excess argument. The marginal on $n$ tangential sites is a one-dimensional mixed Gaussian strip in the normal direction with an analytic matrix symbol. Its interval entropy has the expansion $S_W(n)=W s(n)+e(n)+o(1)$. Thus at fixed $\ell,b$,

$$ I_W(\ell,b)= W\gamma(\ell,b)+\beta(\ell,b)+o(1),\qquad
\beta=2e(b+\ell)-e(b)-e(b+2\ell). $$

This establishes the existence of the intercept separately at every geometry. It gives no uniform remainder estimate when $\ell$ also grows. The finite ribbon has two entanglement boundaries; $\beta/2$ is the per-boundary excess in the symmetric ribbon convention. This signed, bulk-subtracted quantity differs from the original nonnegative CMI. A rate for $\beta$ requires separate measurements. [Fixed-width entropy-excess proof](../growing_interval_cmi/theory.md)

For each fixed integer $k>0$ (and more generally along integer lengths with fixed admissible ratio), the iterated limits for the raw CMI in the extended reals are therefore

$$
\lim_{\ell\to\infty}\lim_{W\to\infty} I_W(\ell,k\ell)=+\infty,\qquad
\lim_{W\to\infty}\lim_{\ell\to\infty} I_W(\ell,k\ell)=0.
$$

The CMI per unit width does vanish. Each transverse-momentum fiber is a pure gapped one-dimensional Gaussian state. Its projector satisfies $|(P_q)_{uv}|\le K_\mu e^{-\mu |u-v|}$ uniformly in $q$ for any $\mu$ below the nearest complex tangential singularity. This follows by shifting the Fourier contour. Its interval entropies $S_q(L)$ are bounded uniformly in $L$. Indeed $h(x)\le c_\alpha[x(1-x)]^\alpha$ for $0<\alpha<1$. Projector purity gives $P_J(1-P_J)=P_{J\bar J}P_{\bar JJ}$. Diagonal concavity and the exponential kernel bound reduce the entropy estimate to a convergent sum across the two ends of $J$. Strong subadditivity makes the entropy increments nonincreasing, and bounded entropy implies that they tend to zero.

To obtain an exponential envelope using only finite regions, enlarge both ends to length $L\ge\ell$. Strong subadditivity gives $I_q(\ell,b,\ell)\le I_q(L,b,L)$. For these enlarged regions the Araki–Lieb inequality gives $S(AC)\le S(ABC)+S(B)$, hence

$$I_q(L,b,L)\le I_q(A:C)+2[S_q(L+b)-S_q(L)].$$

The bracket tends to zero as $L\to\infty$ at fixed $b$. To bound the ordinary mutual information, delete the cross-covariance $V$ of $A,C$ to obtain their product covariance. The MI is the change in $\operatorname{tr}h$. For $0<\alpha<1$ this change is bounded by $C_\alpha\operatorname{tr}|V|^\alpha$. Extend $h$ by zero outside $[0,1]$ and decompose the off-diagonal perturbation into signed rank-one eigenprojections. For a rank-one step of norm $s$, interlacing bounds the absolute spectral counting-function difference by one, with integral $s$. Integrating against $|h'|$ gives at most $2h(\min(s/2,1/2))\le C_\alpha s^\alpha$, also for intermediate matrices whose spectrum leaves $[0,1]$. Summing the steps gives the trace estimate. Concavity on the diagonal of $VV^\dagger$ bounds $\operatorname{tr}|V|^\alpha$ by $\sum_{u,v}|V_{uv}|^\alpha$. At most $j$ longitudinal site pairs across the gap have displacement $b+j$. The sum is bounded independently of $L$ and $q$ by $C_{\alpha,\mu}e^{-\alpha\mu b}$. Taking $L\to\infty$ in the inequality and averaging over $q$ gives the same exponential envelope for $\gamma(\ell,b)$. Its measured decay can be faster.

For the isotropic model, the first singularity in a given fiber lies at imaginary momentum of magnitude $\operatorname{arccosh}(C/(2|a|))$ when $a\ne0$. Minimizing over $q$ gives $\kappa_{\min}=\min(|\log|m+1||,|\log|m-1||)$ with $\log0$ interpreted as $-\infty$. Indeed $C/(2|a|)$ is fractional linear in $\cos q$ on either side of a zero of $a$. These scales help interpret numerical slopes. The argument above does not identify a sharp exponent or prefactor for $\gamma$ or for the boundary excess.

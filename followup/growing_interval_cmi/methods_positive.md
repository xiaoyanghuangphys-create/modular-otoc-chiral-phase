# Positive CMI from strip covariance moments

Run this command from the repository root to regenerate the two comparison tables.

```sh
VECLIB_MAXIMUM_THREADS=1 python3 followup/growing_interval_cmi/positive.py --study
```

## Entropy identity

Let $R_j$ be the covariance of column $j$ with column zero, $T_N=(R_{i-j})_{0\leq i,j<N}$, and $S(N)=\operatorname{tr} h(T_N)$, where $h(x)=-x\log x-(1-x)\log(1-x)$. A column contains both orbitals at each of the $W$ transverse sites. Define $d_n=2S(n+1)-S(n)-S(n+2)$. The rectangular CMI is exactly

$$
I(\ell,b,\ell)=\sum_{u,v=0}^{\ell-1} d_{b+u+v}.
$$

For $M_N=T_N$ and $M_N=1-T_N$ separately, put $D_N(t)=\det(M_N+tI)$ with $D_0=1$. Then

$$
d_n=\sum_M\int_0^\infty \log\frac{D_{n+1}^2}{D_nD_{n+2}}\,dt.
$$

To see the entropy identity, integrate $\log(t+x)$ first with an upper cutoff, using its primitive $(t+x)\log(t+x)-(t+x)$. The balanced determinant combination cancels all upper-end constants and terms linear in $x$. The lower endpoint supplies $-x\log x$ for particles and holes. Strong subadditivity also follows here from a positive integrand. Conditioning the two endpoint columns on the $n$ separating columns gives a Schur complement with diagonal blocks $F,B$ and off-diagonal block $\Delta$. If $K=L_F^{-1}\Delta L_B^{-\dagger}$, where $L_F,L_B$ are Cholesky factors, the log determinant ratio is $-\sum_i\log(1-s_i(K)^2)$. The algorithm evaluates that expression using `log1p` and sums positive contributions.

## Algorithm and convergence checks

The block Levinson recursion increases the prediction order $n$ by one, carrying the forward and backward prediction filters and their error matrices. With monic filters $A_0=B_0=I$, the next covariance is $\Delta=\sum_{j=0}^n A_j R_{n+1-j}$. Use $K_f=\Delta B^{-1},\ K_b=\Delta^\dagger F^{-1}$. For each new order, subtract $K_f B_{n+1-j}$ and $K_b A_{n+1-j}$ from the zero-extended old filters at indices $1\le j\le n+1$. The residual variances update by $F\gets F-K_f\Delta^\dagger$, $B\gets B-K_b\Delta$. This gives all $d_n$ through order $N-1$ in $O(N^2(2W)^3)$ work per integration node. Fermion occupations near zero or one can make the recurrence ill-conditioned at small $t$.

Fourier transforming the infinite-plane lower-band projector evaluated on successively finer periodic quadratures gives the block moments. The normal momentum stays real. Translation of the tangential contour to $k_y+i\sigma$ followed by multiplication by $e^{-j\sigma}$ for $j\ge0$ lowers the absolute FFT roundoff at long separation. For every run the minimum real part of $E^2$ stays positive throughout the contour translation. This can be checked by minimizing $1+(m+u)^2+a_x^2(1-u^2)-2s(m+u)\cosh\sigma$ over $s=\pm1$ and $u\in[-1,1]$. The antiunitary symmetry $R_x\mathcal K$, where $R_x$ reflects the retained rows and $\mathcal K$ conjugates the real-space orbital amplitudes, gives real block moments in a column basis of symmetric and imaginary antisymmetric row combinations. The unitary $R_x\sigma_x$ exchanges particle and hole kernels within every interval.

| Setting | Base | Fine |
|---|---:|---:|
| Momentum grid $N_x\times N_y$ | $96\times1536$ | $160\times2048$ |
| Lower endpoint $\log t$ | −40 | −44 |
| Gauss–Legendre order per log panel of width 4 and on $y=1/t\in[0,1]$ | 10 | 14 |
| Contour shift at occupation contacts | 0.10 | 0.16 |
| Contour shift for $W=1,m=-0.5$ | 0.25 | 0.32 |
| Other occupation-margin controls | 0.45 | 0.54 |
| Sectors | Particle and hole separately | Twice the particle integral |

Every output row retains the fine and base estimates, their relative difference, and the relative change from dropping $t<e^{-36}$ in the fine estimate. If any singular value of $K$ reaches $1-2\epsilon_{\rm mach}$, the affected node stops participating from that order forward. At each order we also drop all lower nodes through the largest failed $t$. The table records that value across both calculations and all contributing orders. The empirical allowance is four times the sum of the absolute mesh and low-$t$ changes, plus $10^{-12}$ times the estimate. A row is flagged as resolved when the allowance is at most 5% and all failed nodes lie below $e^{-36}$. Correlated rounding errors could evade two double-precision calculations. The independent higher-precision and direct entropy calculations give additional comparisons. The allowance measures numerical sensitivity. Integrals and entropies use natural logarithms.

[Implementation](positive.py) · [Analytic open-chain regression](../../tests/test_growing_interval_cmi.py)

[Growing intervals](data/positive_growing.csv) · [Single-column endpoint CMI](data/positive_curvatures.csv)

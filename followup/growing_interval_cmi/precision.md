# High-precision width-two calculation

We compute the real-space covariance of the four modes in each longitudinal column directly from the lower-band projector. All momentum integrations and trigonometric functions use IEEE binary128 (113-bit significand). The normal wave functions are the symmetric linear combination of the two rows and $i$ times the antisymmetric combination. Normal reflection followed by complex conjugation fixes this basis, so every real-space lag block $R_j$ is real. Combined inversion and orbital $\sigma_z$ give $R_{-j}=DR_jD=R_j^T$ with $D=\mathrm{diag}(1,-1,-1,1)$. Normal reflection times orbital $\sigma_x$ exchanges the two bands while preserving every column, so particle and hole determinants agree for each finite interval. We include their factor of two. The code implements this real four-dimensional representation independently of the complex strip routines. [Implementation](precision.cpp)

Let $T_n(t)$ be the $n$-column particle covariance plus $tI$, with $\det T_0=1$. Gaussian entropy and nested determinants give the unit-endpoint curvature $d_b$ at buffer $b$ from the integral over $t>0$ of

$$
2\log\frac{\det T_{b+1}^2}{\det T_b\det T_{b+2}} .
$$

The code uses two independent factorizations. The first uses the forward block reflection coefficients with the exact inversion relation between the forward and backward predictors. Each normalized reflection $K$ contributes $-2\log\det(1-KK^T)$. The long predictor recursion becomes unstable for the order-eight contact at very small $t$ and lag near 600. The long octic runs use the following Cholesky factorization.

Set $T_{j+1}=LL^T$, $F_j=L_{jj}L_{jj}^T$, and $g_j=(L^{-1})_{j0}$, numbering columns from zero. The first diagonal block of $T_{j+1}^{-1}$ is $\sum_{i=0}^j g_i^Tg_i$. Inversion symmetry gives its value before the last column was added as $(DF_{j-1}D)^{-1}$. Applying the determinant lemma, the integrand at buffer $j-1$ is

$$
2\log\det(1+ZZ^T),\qquad Z=g_j D L_{j-1,j-1}.
$$

The banded factorization costs $O(nM^2)$ fixed-size matrix products for $n$ lags and covariance bandwidth $M$. The lower Cholesky factor is built row by row. Forward substitution gives $g_j$ at the cost of another $O(M)$ products per row. Every diagonal pivot must be positive. We evaluate each four-dimensional log determinant by symmetric elimination of the signed correction to the identity using scalar log1p on the pivots. The production matrix products use double-double arithmetic (two 53-bit components with fused-multiply-add product residuals). Small solves, trigonometric parent coefficients and determinant logs use binary128. The independent binary128 check runs also perform every matrix product in binary128. The positive integrands are rounded to binary64 for the final positive weighted sum.

Composite Gauss–Legendre quadrature integrates $u=\log t$ from $-U$ to 0. A separate Gauss rule integrates $1/t$ from 0 to 1. The stored lowest-eight-log-units column is the portion of the integral contained in $-U\le u<-U+8$. A conservative bound on the omitted $0<t<t_0=e^{-U}$ part of the growing CMI is

$$
8\ell\left[(1+t_0)\log(1+t_0)-t_0\log t_0\right].
$$

For each channel the Schur complement of $A$ given $B$ has norm at most $1+t$, whereas that given $BC$ has smallest eigenvalue at least $t$. The determinant ratio uses the $4\ell$ modes of $A$. Doubling the resulting log bound gives the expression above. This bound applies to the physical positive covariance. Finite parent meshes, covariance bandwidth and the quadrature of the retained integral are checked numerically.

## Reproduction

Run from this directory with NumPy and GCC linked to libquadmath. The Python driver searches for g++-15, then g++. The CXX environment variable can select another compatible compiler. The CSV tables contain one row per integer buffer and per integer growing interval. The banded method truncates covariance lags beyond the chosen bandwidth. Changing that bandwidth in the two long octic runs tests the physical effect alongside mesh and quadrature refinement. [Driver](precision.py)

```sh
python3 precision.py --mass=-0.5 --tag base
python3 precision.py --mass=-0.5 --tag fine --order 7 --nx 320 --ny 2560
python3 precision.py --mass=-1 --lag 384 --tag base
python3 precision.py --mass=-1 --lag 384 --tag fine384 --order 7 --nx 320 --ny 2560
python3 precision.py --mass=-1 --tag band80 --band 80 --order 5 --cut 64
python3 precision.py --mass=-1 --tag fine --band 96 --order 7 --cut 72 --nx 320 --ny 2560
for m in -1 -0.5
do
  python3 precision.py --mass "$m" --tag quadcheck --mode quad --lag 192 --nx 320 --ny 1536 --width 3 --order 6 --cut 84
done
```

The defaults are 256 normal and 2048 tangential parent momenta, maximum lag 768, $U=80$, logarithmic panel width 4 and quadrature order 4. For maximum lag $N$, the triangular curvature sum includes all lengths with $(k+2)\ell-2<N$.

## Numerical checks

For the octic contact, changing the Cholesky bandwidth from 80 to 96 while increasing the parent mesh and quadrature order changes the growing-interval table by at most 0.445% over all 576 rows. At like quadrature order and parent mesh, the 96-band result agrees with the independent full-lag predictor through lag 384 within $2.1\times10^{-10}$ relative on every growing-interval entry. At the separate binary128 integration settings through lag 192 the maximum relative difference is $1.49\times10^{-4}$. The physical low-$t$ omission bound at the largest $\ell=256$ is $8.05\times10^{-27}$ nats for $U=72$. The last eight included log units contribute at most $2.90\times10^{-10}$ of a tabulated growing-interval value. The integral over the resolved domain remains positive term by term. [Production data](data/precision_fine_m-1_growing.csv) · [Bandwidth and mesh check](data/precision_band80_m-1_growing.csv)

For the quartic contact, changing the parent mesh and increasing the panel order from 4 to 7 changes the growing-interval CMI by at most 1.01% over all 576 rows. The independent binary128 check at a different fine quadrature agrees with production within $3.51\times10^{-5}$ relative on every common row. [Production data](data/precision_fine_m-0.5_growing.csv) · [Binary128 check](data/precision_quadcheck_m-0.5_growing.csv)

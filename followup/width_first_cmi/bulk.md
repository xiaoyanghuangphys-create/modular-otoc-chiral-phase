# CMI density per unit depth

For each fixed longitudinal interval size $n$, let $P_n(x)$ be the $2n\times2n$ correlation matrix obtained from the lower-band projector at transverse momentum $x$. The bulk entropy per row of a rectangle of length $n$ is $\bar S(n)=\int_{-\pi}^{\pi}\operatorname{tr}h(P_n(x))\,dx/(2\pi)$, with natural logarithms. The bulk CMI per row is $q=2\bar S(b+\ell)-\bar S(b)-\bar S(b+2\ell)$. This integral takes the transverse thermodynamic limit before the longitudinal scaling limit. The [merged table](data/bulk_density.csv) records all four Hamiltonians, individual estimators and empirical numerical allowances.

## Direct interval calculations

We first integrate eigenvalue entropies of the physical interval covariance on $48\times256$ and $96\times512$ transverse and longitudinal momenta. The tangential Toeplitz moments of each two-orbital fiber are real. Transverse fibers at opposite momenta have the same entropy by band complementation and orbital exchange. [Implementation](bulk.py) · [Direct data](data/bulk_direct.csv)

An independent evaluation uses the purity of each infinite-chain fiber, $P_I(1-P_I)=P_{I,I^c}P_{I^c,I}$. Approximate the cross block by retaining the nearest $H$ exterior columns on each side of the interval $I$. A singular value $s$ then gives the smaller occupation $v=2s^2/(1+\sqrt{1-4s^2})$, which avoids subtracting a nearly pure occupation from one. Summing $h(v)$ over these singular values gives the interval entropy. The coarse calculation uses $H=36$, 96 transverse and 768 longitudinal momenta. The fine result uses $H=48$, 1024 longitudinal momenta, and 192 transverse momenta (384 at $m=-0.5$). Even this direct method ultimately loses precision in the CMI difference. Its allowance in the merged table is four times the fine/coarse difference plus $3\times10^{-15}$ nats/row. [Leakage SVD](bulk_hankel.py) · [Interval checks](data/bulk_hankel.csv)

## Resolving the exponential tail

For each pure fiber, let $M(n)$ be the mutual information between the two exterior half-lines on either side of $n$ consecutive sites. Complementarity gives $S(n)=2S_{\mathrm{cut}}-M(n)$. Thus $q$ is the transverse average of $M(b)-2M(b+\ell)+M(b+2\ell)$. This combination subtracts small quantities that differ strongly in magnitude once $\ell$ grows. Approximate each exterior half-line by an interval of $H$ columns and check convergence by increasing $H$.

For a positive shift $t$ of the covariance, whiten the cross block of the two intervals using the local factors $(P_L+t)^{-1/2}$ and $(P_R+t)^{-1/2}$. Integrating $-\sum_j\log(1-\sigma_j(K)^2)$ over $t$ gives the particle contribution to $M$; here $K$ is the whitened cross block. The hole contribution is identical because global orbital spin reversal combined with longitudinal reflection and conjugation exchanges the bands and preserves this pair of intervals. This log-determinant integral follows by integrating the eigenvalue representation of $-v\log v$. [Exterior solver](bulk_tail.py)

Write the occupied-Bloch-orbital map restricted to one exterior interval as $F=U\,\mathrm{diag}(s_i)V^\dagger$. The translated interval has the same singular values. In this basis

$$K_{ij}(t)=\frac{s_i}{\sqrt{s_i^2+t}}\,
                  [V^\dagger e^{i(H+n)k_y}V]_{ij}
                  \frac{s_j}{\sqrt{s_j^2+t}}.$$

For well-conditioned pairs, a second expression evaluates the physical cross block by moving the longitudinal Fourier contour toward the nearest upper-half-plane branch point, then rotating by $U$. The contour has $\operatorname{Im}k_y>0$, with the inverse transform convention $e^{i j k_y}$. Its height is a prescribed fraction of the branch-point distance, capped at 2. Use this expression when $s_i s_j$ exceeds the Frobenius norm of the physical cross block; the normalized Bloch overlap handles the other pairs.

The trace $\operatorname{tr} KK^\dagger$ is integrated analytically. For occupations $a=s_i^2$, $b'=s_j^2$, its scalar factor is $ab'\log(a/b')/(a-b')$ with the continuous equal-occupation limit. Composite Gauss–Legendre rules in $\log t$ below one and $1/t$ above one integrate the remaining positive terms. At nodes where $z=\operatorname{tr}KK^\dagger$ is small, the omitted remainder is bounded by $z^2/[2(1-z)]$. Near-unit singular values at numerical resolution are assigned the bound $2H\log(1+1/t)$ for that sector at that node. The table preserves the integrated remainder. For $t<t_0$ a conservative bound on the omitted entropy integral for the final CMI is $16H[(1+t_0)\log(1+t_0)-t_0\log t_0]$.

The exterior allowance sums four times the change in $q$ under numerical refinement, the integrated remainder, the low-$t$ allowance, and an absolute arithmetic floor. The floor is the larger of $16(2H\epsilon_{\rm mach})^2$ and eight times the largest computed $M(n)$ at control separations $n=96,128,160$. With $m=-1.5,-1$ it excludes the noisy $\ell=40,48$ points at $k=1$. This floor and the cutoff-in-width check are empirical. The merged table selects the method with the smaller absolute allowance at each point. A value must exceed five allowances for the resolution flag. [Floor control](data/bulk_floor.csv) · [Selection and checks](bulk_compare.py)

## Results and reproduction

Of 201 geometries, 166 pass the resolution criterion. For $k=1$ the largest resolved $\ell$ is 36 at isotropic $m=-1.5,-1$, 64 at $m=-0.5$, and 40 at $m=-1,\ a_x=0.7$. For the isotropic mass $m=-0.5$, $q(48,1)=2.6641\times10^{-20}$ and $q(64,1)=4.6451\times10^{-26}$ nats/row, with an allowance of $6.58\times10^{-27}$ at the latter point. These values describe the slope in width of the unnormalized strip CMI.

Run the following commands in this directory. Each fine/short pair changes the momentum grids, exterior extent, complex-contour height, quadrature order, small-node threshold and lower cutoff. The $m=-0.5$ calculation also retains an intermediate extent and a separate far-tail run.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 bulk.py
python3 bulk_hankel.py
for m in -1.5 -1 -0.5
do
  python3 bulk_tail.py --mass="$m" --nx 64 --ny 512 --h 12 --order 6 --cut 64 --threshold .00005 --maxgap 48 --tag short
  python3 bulk_tail.py --mass="$m" --nx 96 --ny 512 --h 24 --order 8 --cut 72 --threshold .00001 --shift .72 --maxgap 48 --tag fine
done
python3 bulk_tail.py --mass=-1 --ax .7 --nx 64 --ny 512 --h 12 --order 6 --cut 64 --threshold .00005 --maxgap 48 --tag short
python3 bulk_tail.py --mass=-1 --ax .7 --nx 96 --ny 512 --h 24 --order 8 --cut 72 --threshold .00001 --shift .72 --maxgap 48 --tag fine
python3 bulk_tail.py --mass=-0.5 --nx 80 --ny 512 --h 18 --order 6 --cut 64 --threshold .00004 --shift .63 --maxgap 64 --tag mid
python3 bulk_tail.py --mass=-0.5 --nx 96 --ny 640 --h 30 --order 8 --cut 76 --threshold .00001 --shift .72 --maxgap 64 --tag deep --only-ell 64
python3 bulk_floor.py
python3 bulk_compare.py
```

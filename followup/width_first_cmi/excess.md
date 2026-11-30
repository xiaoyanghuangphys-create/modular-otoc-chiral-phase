# The signed contribution of one entanglement cut

At each fixed $\ell,k$ we also estimate the finite quantity
$$
E_{\ell,k}=\tfrac12\lim_{W\to\infty}
  [I_W(\ell,k)-W\gamma_{\ell,k}],
$$
where $\gamma_{\ell,k}$ is the independently computed infinite-width CMI per transverse row. The factor $1/2$ assigns equal shares to the two equivalent entanglement cuts of the ribbon. The finite part is signed. Its sign and magnitude characterize a correction to the bulk result.

For an $n$-column rectangle hold $n$ fixed and regard the transverse direction as a chain of supercells. The entropy has the form $S(W,n)=W s_n+e_n+o(1)$. The finite constant follows from the previously established bounded interval-entropy excess for an analytic finite-dimensional occupation symbol, applied in this orientation. Hence $2E_{\ell,k}=2e_{(k+1)\ell}-e_{k\ell}-e_{(k+2)\ell}$. This shows that the subtracted limit exists and identifies its value as a difference of surface terms. Its sign can change with $\ell$. The proof allows a width-convergence rate that depends on $\ell$. [Fixed-width entropy argument](../growing_interval_cmi/theory.md)

## Rectangle checks

The excess analysis uses the three isotropic masses. The additional wide-rectangle diagonalizations target $m=-1$ and $m=-0.5$. For 57 geometries shared by the two rectangle implementations, the largest absolute CMI difference is $4.16\times10^{-11}$ nats. The largest real signed-sector matrix has dimension 6144.

The supplementary calculation uses the compressed sign of the parent Hamiltonian $Q=1-2C$ on a $W\times n$ rectangle. The physical involution $U=R_x\sigma_x$ sends $Q$ to $-Q$, and inversion $D=R_xR_y\sigma_z$ commutes with $Q$. Since $U$ anticommutes with $D$, the Hermitian $QD$ preserves the $U=+1$ space of dimension $Wn$. On that space $(QD)^2=Q^2$, and $D$ maps its squared spectrum to the identical one in the $U=-1$ space. If $\lambda_j$ are eigenvalues in the retained sector, the full Gaussian entropy is therefore $2\sum_j h((1-|\lambda_j|)/2)$.

A basis vector of that sector combines spin up at $(x,y)$ with spin down at $(W-1-x,y)$. Forming the even and $i$ times odd combinations of the transverse partners makes the antiunitary $R_x K$ act as complex conjugation. The code builds only the resulting real symmetric $Wn\times Wn$ matrix. Its kernel is the Fourier transform of the two-dimensional lower-band sign on a $384\times512$ periodic grid. The largest-width and length settings listed below remain within half of each circumference. [Signed-spectrum implementation](excess_rectangles.py) · [Independent rectangle method](finite.md)

The analysis forms $(I_W-W\gamma)/2$ at each width and reports the estimate at the largest $W$ with at least three widths available. Each row includes the previous two widths and the spread across their values. On overlapping raw-CMI measurements, it takes the primary result with the smaller allowance and adds sensitivity to the difference between the implementations by taking the larger of that allowance and four times the intermethod spread. For the signed-spectrum calculation its raw allowance is $\epsilon|\log\epsilon|\,W[n_1+2n_2+n_3]$ with $n_j=(k+j-1)\ell$. This scale models the entropy effect of near-pure levels rounded at machine precision. The per-cut allowance at each width is half of the sum of the raw allowance and $W$ times the bulk-density allowance. The final allowance adds twice the spread across the last three widths. A signed estimate is flagged as resolved if it exceeds three allowances in magnitude and the three-width spread is at most 10% of its magnitude. These empirical checks quantify the observed width drift and numerical sensitivity. They do not bound the remaining extrapolation error rigorously. [All measured widths](data/excess_widths.csv) · [Width summaries](data/excess_summary.csv)

## Length dependence

At $k=1$, the regular $m=-1.5$ case gives approximately $-1.06\times10^{-2}$ at $\ell=1$, $-8.58\times10^{-5}$ at 4 and $-2.09\times10^{-7}$ at 8. The sign also matters at the quartic contact. At $m=-0.5$, the excess changes from $-1.52\times10^{-5}$ at $\ell=8$ to $+1.23\times10^{-6}$ at 12. Its subsequent positive values are about $6.62\times10^{-7}$, $4.98\times10^{-8}$ and $3.52\times10^{-9}$ at $\ell=16,32,64$.

For the eighth-order contact at $m=-1$, the excess is about $2.38\times10^{-6}$, $5.65\times10^{-8}$ and $7.2\times10^{-10}$ at $\ell=8,16,32$. At $\ell=32$, changing the widest rectangle from $W=48$ to 64 changes the estimate from $6.88\times10^{-10}$ to $7.18\times10^{-10}$, inside the empirical numerical allowance. The independent $k=2$ scan also shows decreasing positive tails at both exceptional masses. Conservative conclusions concern the decreasing measured magnitudes. The highest-$\ell$ factor-of-two estimates at $k=1$ are about 3.8 in the quartic case and 6.3 in the eighth-order case, with different accessible windows and widths. These finite-window slopes leave the asymptotic exponents of the subtracted observable open. The unnormalized CMI has the extensive positive bulk contribution at each of these fixed lengths.

To reproduce the additional signed-spectrum scans, run these commands in this directory with the pinned scientific Python libraries. The final reduction also reads the rectangle and bulk-density data from the other two calculations.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for m in -1 -0.5
do
  python3 excess_rectangles.py --mass "$m" --w 24 32 48 64 --ell 8 12 16 24 32 --k 1 2 --cap 4608
done
python3 excess_rectangles.py --mass=-0.5 --w 12 16 24 32 --ell 32 48 64 --k 1 --cap 4608 --tag long
python3 excess_rectangles.py --mass=-1 --w 64 --ell 32 --k 1 --cap 6144 --tag octdeep
python3 excess_rectangles.py --mass=-0.5 --w 32 --ell 64 --k 1 --cap 6144 --tag quartdeep
python3 excess.py
```

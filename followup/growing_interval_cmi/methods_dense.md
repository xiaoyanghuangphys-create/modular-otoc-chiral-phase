# Direct Gaussian entropy check

Each interval contains all sites in $W$ transverse layers and $n$ consecutive longitudinal columns. We use the repository's occupied-band QWZ projector on periodic $80\times2048$ and $160\times4096$ momentum grids. A two-dimensional inverse FFT gives its real-space kernel. For each width, we construct the largest required rectangle and take its principal submatrices for the smaller rectangles. Each covariance has dimension $2Wn$. The fine-grid estimate uses all eigenvalues of this matrix to evaluate the von Neumann entropy in nats. We evaluate $2S((k+1)\ell)-S(k\ell)-S((k+2)\ell)$ with compensated summation. [Source](dense.py)

The independent checks use the coarse momentum grid, an upper-triangle QR eigensolver in place of the fine-grid lower-triangle LAPACK EVR solver, and an entropy folded around occupation one half. Transverse reflection composed with orbital exchange takes the Hamiltonian to its negative and leaves the rectangle invariant. Its covariance therefore has matched occupations $u,1-u$, making twice the entropy of the lower spectral half an independent numerical estimate. The raw interval tables retain the extreme eigenvalues before clipping small roundoff excursions into the physical interval. [Isotropic entropies](data/dense_entropies.csv) · [Deformed-strip entropies](data/dense_ax0.7_entropies.csv)

For each CMI row we take its allowance as the larger of four times the largest absolute change in these checks and eight times machine epsilon times the sum of the absolute weighted entropies. A point is labeled resolved when its value exceeds three allowances. This is an empirical numerical resolution criterion. The isotropic run resolves 515 of 704 triples. Its allowances range from $1.3\times10^{-14}$ to $9.1\times10^{-11}$ nats. All 50 deformed-strip triples pass. The tables include the signed unresolved results for auditing. [Isotropic CMI](data/dense_cmi.csv) · [Deformed-strip CMI](data/dense_ax0.7_cmi.csv)

## Width and deformation

The table uses $k=1$ and the last resolved factor-of-two pair on each scan. The exponent is $p_{\rm eff}=\log_2[I(\ell/2)/I(\ell)]$. Widths have different maximum matrix dimensions in units of interval length. Exponents should be compared at common lengths when assessing width dependence.

| $m$ | $a_x$ | $W$ | $\ell$ | CMI (nats) | $p_{\rm eff}$ |
|---:|---:|---:|---:|---:|---:|
| −0.5 | 1 | 2 | 96 | 1.5955e−9 | 3.968 |
| −0.5 | 1 | 3 | 64 | 7.7526e−9 | 3.917 |
| −0.5 | 1 | 4 | 48 | 2.3224e−8 | 3.856 |
| −0.5 | 1 | 6 | 32 | 1.0840e−7 | 3.830 |
| −1 | 1 | 2 | 48 | 1.0714e−10 | 6.943 |
| −1 | 1 | 3 | 48 | 9.6314e−11 | 6.879 |
| −1 | 1 | 4 | 48 | 9.0857e−11 | 6.888 |
| −1 | 1 | 6 | 32 | 1.5650e−9 | 6.315 |
| −1 | 0.7 | 2 | 96 | 5.1348e−7 | 2.010 |

At the common scale $\ell=32$, increasing width from 2 to 6 changes the CMI from $1.237\times10^{-7}$ to $1.084\times10^{-7}$ at $m=-0.5$ and from $1.908\times10^{-9}$ to $1.565\times10^{-9}$ at $m=-1$. The direct isotropic $m=-1$ acceleration towards a larger power is visible before entropy subtraction loses the tail. Width one and both regular controls ($m=-1.5,+2.5$) already decay rapidly over the resolved range.

The $a_x=0.7$ deformation of $m=-1,W=2$ preserves the Chern number and has a previously derived quadratic occupation contact. At $\ell=80$, the measured $k=2,4$ CMIs divided by the $k=1$ CMI are 0.14720 and 0.016722. An interval entropy correction $-D/n^2$ predicts 0.14773 and 0.016818. Between half the largest resolved sampled length and that length, the exponents are 2.010, 2.006 and 2.004 for $k=1,2,4$. This is a separate control motivated by the known quadratic band contact. [Strip contact derivation](../noiseless_boundary_markov/sections/spectral.md)

Run both profiles from the repository root.

```sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 followup/growing_interval_cmi/dense.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 followup/growing_interval_cmi/dense.py --anisotropy 0.7 --masses -1 --widths 2 --dim-cap 1920
```

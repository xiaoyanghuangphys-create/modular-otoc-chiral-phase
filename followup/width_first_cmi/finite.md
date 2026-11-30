# Direct finite-width rectangles

At fixed $\ell$ and aspect ratio $k$, the three adjacent rectangles span the same $W$ rows. Starting from the occupied lower-band projector of the infinite-plane QWZ insulator, the numerical approximation evaluates the projector on $384^2$ and $512^2$ periodic momentum grids. The inverse two-dimensional FFT supplies each rectangle covariance $C_{W,n}$. Its von Neumann entropy in nats is $\mathrm{tr}[-C\log C-(1-C)\log(1-C)]$. The resulting CMI is $I_W=2S_{W,(k+1)\ell}-S_{W,k\ell}-S_{W,(k+2)\ell}$. Both momentum grids enclose every rectangle, with its longest side at most half the smaller period. [Direct solver](finite.py)

The covariance commutes with inversion $J=R_x R_y\sigma_z$, where both coordinate reflections act about the rectangle center. Normal reflection times $\sigma_x$ exchanges the particle and hole matrices and anticommutes with $J$. The two inversion sectors therefore have identical entropies. Transverse reflection combined with complex conjugation permits a real matrix representation. In the transverse coordinate, use the symmetric combinations of reflected pairs and $i$ times the antisymmetric combinations. In this real basis, restrict the longitudinal coordinate to pairs with the required inversion parity, accounting for an unpaired midpoint when $n$ is odd. Diagonalizing this real $Wn$-dimensional sector and doubling its entropy gives the full-rectangle result. For isotropic masses, square-lattice rotation also relates the entropies of a rectangle and its transposition. The tables of individual interval entropies store the shorter dimension first in that case. The anisotropic control retains its physical orientation.

The primary scan uses the positive inversion sector with LAPACK EVR on the larger parent grid. The check uses the negative inversion sector with LAPACK EVD on the smaller grid. Selected short rectangles also undergo unrestricted complex diagonalization using both orbitals and all spatial sites. The CMI allowance is the larger of four times the weighted absolute differences of the three interval entropies between runs and $32\epsilon_{\rm mach}$ times the sum of their absolute weighted values. A signed adjacent-width slope is $(I_{W_2}-I_{W_1})/(W_2-W_1)$. Its empirical allowance is the sum of the two CMI allowances divided by the width difference. The slope resolution flag requires its magnitude to exceed three allowances. These allowances measure floating-point and parent-grid sensitivity. Finite-width dependence is independently tested against other widths and the bulk density. [Adjacent-width slopes](data/finite_slopes.csv)

## Width dependence

At $k=1$ and $\ell=4$, the primary grid yields the following raw CMIs and large-width increments.

| Isotropic $m$ | $I_2$ | $I_{32}$ | $I_{64}$ | $I_{128}$ | $(I_{128}-I_{96})/32$ |
|---:|---:|---:|---:|---:|---:|
| −1.5 | 0.00020972 | 0.0049726 | 0.010117 | 0.020406 | 0.00016076009 |
| −1 | 0.00045104 | 0.0049929 | 0.0099564 | 0.019883 | 0.00015511046 |
| −0.5 | 0.00084206 | 0.029093 | 0.059455 | 0.120180 | 0.00094881780 |

The increments agree with the independent bulk fiber densities within $5\times10^{-13}$ nats per row. The same-Chern anisotropic control $m=-1,a_x=0.7$ gives $I_{64}=0.024138$ and a slope of $0.0003782473$ on $48\to64$ at the same lengths. At $\ell=12$, the isotropic $m=-1$ raw CMI first declines from $9.10\times10^{-7}$ at $W=2$ to $6.01\times10^{-7}$ at $W=16$, then increases. A shallow finite-width minimum can resemble convergence when the bulk slope is small. [Regular strip](data/finite_m-1.5_ax1_cmi.csv) · [Eighth-order contact](data/finite_m-1_ax1_cmi.csv) · [Quartic contact](data/finite_m-0.5_ax1_cmi.csv) · [Quadratic control](data/finite_m-1_ax0.7_cmi.csv)

The baseline isotropic scan includes 714 CMI triples across the three masses, widths $2,4,8,12,16,24,32,48,64,96,128$, lengths $1,2,3,4,6,8,12,16,24,32$, and $k=1,2,4$, subject to $W(k+2)\ell\le1536$. The 36 additional wide triples use $k=1$, $\ell=6,8,12,16,24,32$, and $1536<W(k+2)\ell\le3072$. The anisotropic scan adds 189 triples with $W(k+2)\ell\le768$. Together these give 939 finite-strip CMIs and 819 adjacent-width differences. Signed values below the numerical floor are retained. At all 146 mutually resolved isotropic baseline points shared with the earlier full-matrix calculation, the discrepancy was at most 0.203 times the sum of the two empirical allowances. [Earlier unrestricted spectra](../growing_interval_cmi/methods_dense.md) · [Wide regular strip](data/finite_wide_m-1.5_ax1_cmi.csv) · [Wide eighth-order strip](data/finite_wide_m-1_ax1_cmi.csv) · [Wide quartic strip](data/finite_wide_m-0.5_ax1_cmi.csv)

## Reproduction

Run from this directory with the repository Python dependencies.

~~~sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 finite.py
python3 finite.py --wide
python3 finite.py --masses=-1 --ax 0.7 --cap 768
python3 finite.py --summarize
~~~

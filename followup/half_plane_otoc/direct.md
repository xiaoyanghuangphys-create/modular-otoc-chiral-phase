# A semi-infinite calculation in a boost eigenbasis

A second half-plane solver uses neither a finite normal strip nor a truncation of the cross-cut covariance. At each tangential momentum it obtains the boundary spectral weights from smooth integrals of two-component bulk wavefunctions. The normal direction is infinite at the outset. A separate finite Jacobi calculation checks these integrals. This construction uses the isotropic transverse hopping of the three primary models.

## The single-cut spectral measure

Write the normal momentum as $z$, tangential momentum as $k$, $a=m+\cos k$, and $b=\sin k$. In the $\sigma_y$ eigenbasis the Bloch Hamiltonian and energy are
$$
 H(z)=\begin{pmatrix} b&a+e^{-iz}\\a+e^{iz}&-b\end{pmatrix},\qquad E^2=1+a^2+b^2+2a\cos z.
$$
On the full normal line define $X=x+1/2$ and $J=(XH+HX)/2$. The bond connecting cells $-1$ and $0$ has zero coefficient in $J$, so each half-line reduces this operator. Both full-line band projectors $P_\eta$, $\eta=\pm1$, also reduce $J$. Indeed in momentum space $X=i\partial_z+1/2$, and the differentiated unit Bloch vector is perpendicular to the Bloch vector, giving $\{H,\partial_z P_\eta\}=0$. The resulting bandwise first-order operators have smooth coefficients and $E>0$ on a compact circle. Their periodic self-adjoint realizations give the full-line operator by unitary change of variables. The normal reflection $x\mapsto-1-x$ combined with the *original*-orbital $\sigma_x$ reverses both $X$ and $H$, preserves $J$, and exchanges the two halves and the two energy bands. The use of a linearly weighted hopping operator is related to Eisler's half-chain construction for nonrelativistic fermions. The derivation below keeps the Berry phase of the two-component QWZ fiber and extracts the physical edge weight from both Bloch sectors. [Eisler, J. Stat. Mech. 013101 (2025)](https://arxiv.org/abs/2410.16433v1)

Choose periodic spinors $u_+,u_-$ with constant frame determinant and write $u_+^\dagger\partial_z u_+=i\beta(z)$, $B=\int\beta\,dz/(2\pi)$. Define the coordinate $\theta(z)=\Delta\int_0^z E(t)^{-1}dt$, with $\Delta^{-1}=\int E^{-1}\,dz/(2\pi)$. The spacing $\Delta$ is positive. The periodic, normalized eigenvectors in the two full-line bands can be chosen as
$$
 \Psi_{\eta j}(z)=\sqrt{\Delta/E(z)}\,u_\eta(z)
 \exp\!\left\{ iz/2-i\eta\int_0^z\beta(t)dt
             -i\eta(j+1/2-B)\theta(z)\right\},\qquad
 \xi_j=\Delta(j+1/2-B).
$$
Substitution in $J=iH\partial_z+iH'/2+H/2$ proves the equation. Each band is a conjugated scalar derivative on the $\theta$ circle, with one eigenvector for each integer $j$. Thus every full-line level has multiplicity two. Since the right and left restrictions are unitarily equivalent and their direct sum is the full operator, exactly one direction at each $\xi_j$ belongs to the retained half-line.

Let $u$ be the local physical orbital at $x=0$ and $L_j=|\langle\Psi_{-,j},u\rangle|$, $H_j=|\langle\Psi_{+,j},u\rangle|$. The normal integrals use measure $dz/(2\pi)$. The projection of $u$ onto the full $j$-eigenspace lives in the retained half-line. Its squared norm is $r_j=L_j^2+H_j^2$. The compressed occupied projector acts as a scalar on that one-dimensional space. Its expectation in the normalized projection gives
$$
 p_j=L_j^2/r_j,\qquad h_j=H_j^2/r_j,\qquad
 \varepsilon_j=2(\log H_j-\log L_j).
$$
A zero-weight sector drops out. The doubled quarter and three-quarter cross weights are $2L_j^{1/2}H_j^{3/2}$ and $2L_j^{3/2}H_j^{1/2}$. These expressions avoid subtraction from an occupation rounded to one. The physical orbital has equal components in the two $\sigma_y$ basis vectors. No affine relation between $\varepsilon_j$ and $\xi_j$ is assumed. A gauge change at $b=0$ may relabel the integer $j$.

## Controls and precision

The Fourier antiderivative of the periodic zero-mean parts of $1/E$ and $\beta$ supplies the rapidity and Berry phases. Direct integration of $\Psi_{\eta j}$ yields $L_j,H_j$, followed by the tangential positive-sign Fourier transform of each weighted positive modular phase. The three discretizations use $(N_k,N_z,J_{\max})=(4096,128,12),(16384,192,16),(32768,256,20)$ with distinct tangential twists. The signed samples cover times through 512 and both velocity signs. All use $|y|\le N_k/4$. In the raw tables $X,Z$ include their factor of two, and $U$ denotes the ordinary kernel.

For the retained levels we use an empirical $2\times10^{-14}$ absolute error in each Bloch overlap modulus. Completeness $\sum_jr_j=1$ bounds the omitted spectral weight by the positive part of $1-\sum_{\rm kept}r_j$ plus the propagated retained-weight errors. Each retained weighted phase has the form $L^\ell H^h e^{2is(\log H-\log L)}$. Bounding the derivative along the straight line joining two pairs of log moduli gives a factor $\sqrt{\ell^2+4s^2}|\delta\log L|+\sqrt{h^2+4s^2}|\delta\log H|$, capped by 2 times the maximum amplitude. When the modulus error includes zero the envelope uses the full phase range. The comparison adds four times the coarse/fine kernel change, propagates errors through the quadratic and quartic contour terms, and flags $|G|>3$ allowances. This budget is conditional on the overlap accuracy and empirical angular quadrature. A small point value inside the allowance supplies no fitted rate.

For an independent normal-direction check, the retained boost in the ordered $\sigma_y$ basis is a Jacobi matrix with diagonal $\pm(x+1/2)b$ and alternating off-diagonals $(x+1/2)a,x+1$. Diagonalize 80 cells, Fourier transform each padded vector and independently measure the positive squared norms of its projections onto both bulk bands on 384 normal points. A truncated Jacobi vector can live near its artificial remote end. Its padded residual includes $80$ times the modulus of its last component, which detects these spurious levels. Among 74 comparisons with both overlap moduli above $10^{-5}$ and passing the residual/level checks, the largest discrepancies are $2.2\times10^{-14}$ in $\xi_j$, $5.6\times10^{-16}$ in $r_j$, and $4.4\times10^{-11}$ in $\varepsilon_j$. Three of 276 auxiliary Jacobi rows fail the residual or pairing test and are labeled. [Jacobi comparisons](data/direct_jacobi.csv) · [Signed contour comparisons](data/direct_comparison.csv) · [Boost solver](src/halfline_boost.py)

At $s=64,y=1024$ the three-level solver resolves $G=-5.96\times10^{-10}$ for $m=-1$ and $+2.50\times10^{-8}$ for $m=-0.5$, with allowances $2.36\times10^{-11}$ and $2.90\times10^{-9}$. The regular $m=-1.5$ point is below its $1.21\times10^{-19}$ allowance. At $s=512,y=-4096$ the $m=-1$ signal is $-6.97\times10^{-8}$ with allowance $1.90\times10^{-8}$. Changing the angular grid has a larger effect in the unweighted and near-contact channels. The specialized regular calculation below reaches smaller values with its smooth spectral interpolation.

## Regular mass at high negative velocity

The level spacing of the boost and the local occupation of each level depend on $k$. Different levels can support very different modular speeds on this half-plane. At positive $k$ the measured extremal negative velocities on labels $j=1,2,3,4$ are approximately $-3.07,-3.87,-4.71,-5.55$. These values refer to points passing the stored overlap criterion, with the sampled fraction for each branch recorded in the table. [Band velocities and weights](data/direct_velocities.csv)

Small Bloch overlaps in deeper bands require additional precision. We recompute the transverse primitives and both Bloch overlaps at 42 or 62 decimal digits, with 128 or 256 normal nodes. The positive-$\sigma_y$ basis orbital is cyclic for this regular Jacobi operator because $a\ne0$. Its spectral weight never has an internal node. We interpolate its log weight and the occupation log ratio on eight open Chebyshev panels, with 18 or 26 nodes per panel and boost radii 8 or 10. The first Jacobi row restores the physical orbital's weight by multiplying by $[1+(2\xi_j-b)/a]^2/2$. The final signed Fourier transforms use 32768 or 65536 shifted momenta in double precision. The solver uses the full sum of all retained levels, including interference. Root-finding $-\varepsilon'_j(k)=v$ and inserting the signed curvature phases gives a separate all-real-saddle prediction, assembled in the same contour. It describes isolated saddles at the sampled velocities. Its dominant levels can be identified without taking the OTOC of a sharply truncated spectral window.

| $s$ | $v$ | Signed $G$ | Absolute allowance | Signed saddle sum | RMS in $\lfloor\sqrt{s}\rfloor$ tube |
|---:|---:|---:|---:|---:|---:|
| 128 | −4 | $-2.9563\,10^{-12}$ | $2.29\,10^{-18}$ | $-1.4552\,10^{-15}$ | $1.6559\,10^{-11}$ |
| 512 | −4 | $-7.5093\,10^{-16}$ | $9.61\,10^{-21}$ | $-6.0749\,10^{-16}$ | $1.3368\,10^{-14}$ |
| 1024 | −4 | $-1.0605\,10^{-16}$ | $6.36\,10^{-21}$ | $-1.0650\,10^{-16}$ | $1.3030\,10^{-16}$ |
| 512 | −5 | $+1.1984\,10^{-21}$ | $1.74\,10^{-23}$ | $+1.1900\,10^{-21}$ | $3.0859\,10^{-21}$ |
| 768 | −5 | $-2.3888\,10^{-21}$ | $1.56\,10^{-23}$ | $-2.3954\,10^{-21}$ | $1.8810\,10^{-21}$ |
| 1024 | −5 | $-2.9087\,10^{-21}$ | $1.88\,10^{-23}$ | $-2.9103\,10^{-21}$ | $1.4569\,10^{-21}$ |

At $v=-5$, $s$ times the tube RMS is $1.42,1.58,1.44,1.49$ in units of $10^{-18}$ from $s=256$ through 1024. The pointwise signs and magnitudes approach the independently reconstructed saddle sum. At $v=-4$ the early signal greatly exceeds its real-saddle estimate. By $s=1024$ the two agree to about 0.43%. In the stated gauge the dominant $X$ saddles for $v=-4$ occur on $j=3$ at $k=0.1883,0.7609$, with dominant $Z$ partners on $j=-4$ at the reflected momenta. At $v=-5$ the dominant levels are $j=4,-5$ and the positive saddle momenta are 0.2534 and 0.6877. All retained saddles enter the complex sum. The observed late component is consistent with algebraic decay on these two rays. Identifying a noncancelling contribution after summing the infinite set of saddles at arbitrarily large velocity remains open.

The table's empirical allowances add four times the change in the complex kernels between the two complete integrations and an absolute $3\times10^{-14}$ kernel allowance, then propagate the result through the quadratic and quartic terms. The final grid's maximum spectral-weight sum defect is $4.9\times10^{-15}$. At $v=-6$ the computed late signal is comparable to its saddle estimate, but at $s=1024$ the absolute allowance $4.6\times10^{-26}$ exceeds the point magnitude $2.0\times10^{-27}$. Positive rays $+3$ through $+6$ at $s=1024$ are likewise unresolved. The regular half-plane data do not furnish a directional infinite-time theorem. [Pointwise, tube and saddle comparisons](data/direct_regular_late.csv) · [Individual saddle phases and coefficients](data/direct_regular_saddles_L1.csv)

On the high-precision dispersion grid the fastest sampled left-going speed on positive $k$ grows to 7.23 on $j=6$, 8.92 on $j=8$ and 10.61 on $j=10$. The physical-orbital weights at those points are $4.02\times10^{-9},1.77\times10^{-12},6.85\times10^{-16}$. At five sampled momenta the differences of the first 17 energies ($-8\le j\le8$) agree with the spacing between $j=0,1$ within rounding of the stored double-precision values. These observations support a sequence of increasingly fast weak bands. They establish no uniform statement as $j\to\infty$. [Extrema with mesh comparison](data/direct_regular_branches.csv) · [Measured spacings](data/direct_regular_affine.csv)

![Boost branch speeds, local weights and stationary-phase comparison at the regular mass](figures/direct_regular_boost.png)

To regenerate all data for this solver, run the following commands in this study directory. The multiprecision stage uses mpmath. The second command accepts the optional flag --reuse to read its saved transverse tables.

~~~sh
python scripts/run_direct.py
python scripts/run_regular_boost.py
python scripts/plot_boost.py
python -m pytest -q tests/test_halfline_boost.py
~~~

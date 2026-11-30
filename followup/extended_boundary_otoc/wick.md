# Centered quadratic OTOC on the actual $ABC$ marginal

## Four cyclic Wick insertions

For one-body Hermitian $b$, use $X=d\Gamma(b)-\langle d\Gamma(b)\rangle$. The mean is $\operatorname{tr}(Cb)$, with $C_{ij}=\langle c_j^\dagger c_i\rangle$. Let $p$ and $h=\log[(1-p)/p]$ be occupations and modular energies in the same basis. Write $b$ locally and embed its orthonormal support basis in the mode basis via $U_i$. An evolved support is $e^{ish}U_A$ for the convention $X(s)=e^{isK}X e^{-isK}$, $K=-\log\rho$. For the quarter contour the four insertions are $X_A(s),X_C,X_A(s),X_C$. For distinct slots $i,j=0,\ldots,3$, put $d=(j-i)\bmod4$ and

$$L_{ij}=\begin{cases}-1&i<j\\+1&i>j\end{cases}
U_i^\dagger\left[p^{d/4}(1-p)^{1-d/4}\right]U_j.$$

The bracket is diagonal. Write $M_{ij}=b_i L_{ij}$. A pair contraction is $P_{ij}=-\operatorname{tr}(M_{ij}M_{ji})$. The fourth connected cyclic cumulant is

$$K_4=-\sum_{(i,j,k)\in S(1,2,3)}\operatorname{tr}(M_{0i}M_{ij}M_{jk}M_{k0}).$$

Wick's theorem pairs a creation with an annihilation at another slot. Centering cancels fixed points. Permutations of four slots with no fixed points either have a single four-cycle or two two-cycles. The sign and thermal weights above follow by moving the fermion line past the intervening density powers. Equivalently they result by differentiating the Gaussian generating determinant once at each of four independent bilinear sources. With $Q_A=P_{02}$, $Q_C=P_{13}$ and $F_d=Q_AQ_C$, the measured quarter contour is

$$F=F_d+P_{01}P_{23}+P_{03}P_{12}+K_4.$$

The tables store $G=(F-F_d)/F_d$, $\mathrm{exchange}=(P_{01}P_{23}+P_{03}P_{12})/F_d$ and $\mathrm{K4}=K_4/F_d$. Computing them directly preserves small connected terms. Scaling $X$ by its half-KMS standard deviation $\sqrt{Q_X}$ is meaningful when $Q_X>0$. The many-body operator norm of the centered physical probe is the larger absolute value of $\sum_{\lambda_i>0}\lambda_i-\operatorname{tr}(Cb)$ and $\sum_{\lambda_i<0}\lambda_i-\operatorname{tr}(Cb)$, where $\lambda_i$ are the eigenvalues of its local one-particle $b$. [Cyclic contractions](wick.py) · [Independent Fock-space trace and copy-scaling tests](../../tests/test_extended_bilinear_otoc.py)

## Finite-region state, generator and checks

The state is the actual reduced density matrix of a $W$ by $(k+2)\ell$ rectangle on a gapped periodic approximation to the infinite QWZ plane. A column contains $2W$ modes. $A$ and $C$ occupy the first and last $\ell$ columns. The probe acts only on the outer row $x=0$ inside the indicated interval. For a first- or second-neighbor bond of length $j$ with left endpoint $y$, the envelope is $\sin^2[\pi(y+1/2+j/2)/\ell]$. Only bonds with both endpoints inside the interval are included. Both orbitals have the same bond hopping. The two bulk form factors are $\sin p$ and $2\sin p-\sin(2p)/2$. [Actual rectangle calculation](open_abc.py)

A 2D inverse FFT of the occupied-band projector gives the rectangle covariance. Direct diagonalization determines the middle of its spectrum. For the low-occupation cluster $p<0.02$, construct a factor $F$ with $FF^\dagger=C$ from occupied Bloch spinors. The normal restriction is first compressed by a small singular-value decomposition in each longitudinal momentum. The rectangular restriction is implemented by a longitudinal Fourier transform. Project $F^\dagger$ onto the low-occupation cluster and take its singular-value decomposition. The squared singular values determine $p$ and the right singular vectors refine the low-occupation basis. Normal reflection composed with orbital $\sigma_x$ maps particles to holes in this geometry. It constructs the complementary high-occupation subspace from the refined low states. Storing particle and hole probabilities separately allows the contour factors to retain a small hole probability even when its complementary particle probability rounds to one. The phase floor is $10^{-32}$ in the refined calculation. The smallest primary occupation at $\ell=256$ is $5.57\times10^{-20}$. The check archive also includes a conventional eigensolver with phase floor $10^{-14}$ through $\ell=64$, and separate parent meshes at the two longest comparison lengths.

For comparison with Theorem 3 we evolve $X_A$ with either $\rho_{ABC}$ or the physical $\rho_{AB}$, embedded by the identity on $C$. Both traces retain the same four outer powers of $\rho_{ABC}$. A local-flow replacement preserves the probe mean since $\rho_{AB}$ is stationary under its own modular flow. Its autocorrelation on the outer contour can change. The table records this change separately. In the $ABC$ mode basis let $D$ be the difference of the two evolved one-particle operators and $w=[p(1-p)]^{1/4}$. The centered sandwich error $E=\|\rho^{1/4}(X_\mathrm{full}-X_\mathrm{local})\rho^{1/4}\|_2$ equals $\|wDw\|_F$ up to any residual difference in the means; the code retains the latter in quadrature. For stability form $D$ using the difference of the two evolved support matrices. The exact telescoping inequality gives

$$\frac{|F_\mathrm{full}-F_\mathrm{local}|}{Q_AQ_C}
\le E\frac{\|X_C\|_\infty^2}{Q_C\sqrt{Q_A}}
\left(1+\sqrt{Q_{A,\mathrm{local}}/Q_A}\right).$$

The direct four-point difference involves a subtraction of the two autocorrelation backgrounds. Its entries close to double precision are diagnostics. At $\ell\ge128$ and $s=1$ their magnitude no longer supplies a resolved rate. The sandwich error remains measurable. [Full and shortcut contour results](data/open_primary.csv) · [Operator norm and CMI bounds](data/open_bounds.csv) · [Independent comparisons](data/open_convergence.csv)

At $\ell=64,k=1,m=-1,W=2$ and $s=1$ the nearest-neighbor probe gives $E/\|X_A\|_\infty=1.56\times10^{-8}$ with a one-qubit bound of $0.0313$. At $\ell=256$ the corresponding numbers are $4.88\times10^{-12}$ and $0.00224$. The bound uses the archived growing-interval CMI with its thermodynamic parent quadrature. The theorem is exact for the CMI of the same state. Comparing with the finite-parent computation uses the converged-grid approximation. The ballistic-time bound saturates at its cap. [CMI input](../growing_interval_cmi/data/precision_fine_m-1_growing.csv) · [Theorem and normalization](theorem.md)

## Probe comparison

At the left entanglement crossing of the isotropic $m=-1,W=2$ strip, $\epsilon(q)/q=1.99999933$ at $q=\pm10^{-3}$ for the band with more than $0.999999$ left-row weight. With the specified evolution a wave packet moves towards increasing $y$ for negative $s$. The aligned ray therefore has $s=-(k+1)\ell/2$. All other mass controls use this same clock. Their values are comparisons at fixed time scaling.

At $k=1,\ell=256$ on the aligned ray, the two equal-slope kinetic probes give

| Form factor | $G$ | Exchange/$F_d$ | $\ell K_4/F_d$ |
|---|---:|---:|---:|
| $\sin p$ | 0.012125 | 0.011999 | 0.03230 |
| $2\sin p-\sin(2p)/2$ | 0.003725 | 0.002542 | 0.30295 |

The second parent mesh at $\ell=128,256$ agrees on the two signed arrival rays to $1.8\times10^{-16}$ absolute in $G$. The conventional eigensolver gives agreement through $\ell=64$ to $2.5\times10^{-12}$ on these rays. Reflection changes the preferred time direction with maximum $G$ discrepancy $1.1\times10^{-15}$ over matched $\ell=4,8,16,32$. At $\ell=64$ the nearest-neighbor $G$ reaches $0.535$ at $s=-1.5\ell$, already past the center-alignment time. Kinetic-density smearing leaves appreciable finite-momentum transport and the finite rectangle allows end effects. [Long rectangles](data/open_deep.csv) · [Shape and reflection checks](data/open_convergence.csv) · [Aspect ratio two](data/open_k2.csv) · [Four rows](data/open_w4.csv) · [Regular chiral control](data/open_regular.csv) · [Trivial control](data/open_trivial.csv)

A second construction places an orthonormal pair of packet orbitals entirely on the left-row crossing spinor $(1,i)/\sqrt2$, with midpoint envelopes $\sin^2(\pi u)$ and $\sin(2\pi u)$. In each end interval compress the nearest-neighbor $\sin p$ operator to that pair and divide by its positive eigenvalue. It then has one-body eigenvalues $\pm1$. Both packet occupations approach $1/2$, and its centered operator norm tends to one. At $\ell=256$ in the physical finite $\rho_{ABC}$ the measured $Q_A=0.499801$, and aligned-ray $K_4/F_d=-0.999599$, exchange/$F_d=1.999141$, $G=0.999542$. On the opposite ray $|G|<6\times 10^{-15}$. These values test a mode-counting identity for one selected free chiral channel. [Packet code](packet_open.py) · [Packet scale scan](data/open_packet.csv) · [Second packet mesh](data/open_packet_check.csv)

## Reproduction

A clean rerun of the complete primary density scan reproduced its CSV byte for byte. Replaying the packet scan at $\ell=16,32$ reproduced all 14 corresponding rows exactly. Across 455 raw open-region and packet rows the largest residual in $G-\mathrm{exchange}-\mathrm{K4}$ was $1.2\times10^{-16}$ or smaller. The 200 rows in the flow-bound comparison passed their sandwich and telescoping checks.

Run from this directory. The default normal and tangential grids for the finite density probes have 64 and 1024 momenta, respectively. Single-thread BLAS avoids oversubscribing the small and medium eigensolves.

~~~sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 open_abc.py --full-scan --out data/open_primary.csv
python3 open_abc.py --ell 96 128 --nx 96 --ny 1536 --out data/open_long.csv
python3 open_abc.py --ell 192 256 --nx 64 --ny 1792 --out data/open_deep.csv
python3 open_abc.py --ell 128 256 --nx 96 --ny 2048 --out data/open_long_check.csv
python3 open_abc.py --nx 96 --ny 1280 --method eigh --ell 4 8 16 32 48 64 --out data/open_eigh.csv
python3 open_abc.py --reflect --nx 72 --ny 768 --ell 4 8 16 32 --out data/open_reflect.csv
python3 open_abc.py --k 2 --ell 8 16 32 48 64 --out data/open_k2.csv
python3 open_abc.py --width 4 --ell 8 16 24 32 --out data/open_w4.csv
python3 open_abc.py --mass=-1.5 --ell 8 16 32 48 --out data/open_regular.csv
python3 open_abc.py --mass=2.5 --ell 8 16 32 48 --out data/open_trivial.csv
python3 open_checks.py
python3 packet_open.py --ell 8 16 32 64 128 256 --nx 80 --ny 1792 --out data/open_packet.csv
python3 packet_open.py --ell 32 128 256 --nx 96 --ny 2048 --out data/open_packet_check.csv
~~~

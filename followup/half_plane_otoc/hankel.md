# A single-boundary Fourier calculation

The half-plane is $x\ge0$ with infinite tangential coordinate $y$. The filled-band projector of the isotropic QWZ Hamiltonian has symbol $P=(I-H/E)/2$,
$$H=\sin k_x\,\sigma_x+\sin k\,\sigma_y+(m+\cos k_x+\cos k)\sigma_z,\qquad E=\|H\|.$$
Write $C=P_{++}$ for the compression to $x\ge0$. Compression follows filling the infinite parent. It differs from filling an open-edge Hamiltonian. The probe is the parity of orbital 1 at the first cell, and the Fourier phase is $e^{iky+is\varepsilon}$, with $\varepsilon=\log[(1-p)/p]$ for occupation $p$. Thus positive time moves a branch at velocity $-\partial_k\varepsilon$.

## The half-line operator

Reflect the negative half-line about the bond $(-1,0)$ and apply $\sigma_x$ to its orbitals. Call the resulting identification of the two half-lines $J$. Since $\sigma_x H(-k_x,k)\sigma_x=-H(k_x,k)$, exchanging the two folded copies maps $P$ to $I-P$. In folded coordinates one has
$$
P=\begin{pmatrix}C&B\\B^\dagger&I-C\end{pmatrix},
\qquad B^\dagger=-B,\qquad CB=BC,\qquad BB^\dagger=C(1-C).
$$
The last two identities use $P^2=P$. Hence $D=iB$ is Hermitian, commutes with $C$, and satisfies $D^2=C(1-C)$. Its block at $x,j\ge0$ is $iP_{x+j+1}\sigma_x$, a Hankel matrix. Unlike the semi-infinite Toeplitz covariance, this matrix is compact and exponentially localized about a **single cut**. Increasing the section size $L$ captures more of this operator. There is no second entanglement edge at $L$.

Set $S=I-2C$. A spectral value $\eta=|D|$ corresponds to $t=\sqrt{1-4\eta^2}$ and occupations $p=2\eta^2/(1+t)$ and $1-p$. For either quarter multiplier $f(p)=2p^\gamma(1-p)^{1-\gamma}e^{is\varepsilon(p)}$, $\gamma=1/4,3/4$, the exact joint functional calculus gives
$$
 f(C)=\frac{f(p)+f(1-p)}2+\frac{f(p)-f(1-p)}{2t}\,S ,
$$
where the scalar functions on the right are evaluated at $|D|$. The apparent singularity at $t=0$ is removable. Its second coefficient there is $1-2\gamma+2is$. Both coefficients tend continuously to zero at $\eta=0$ for fixed $s$, even though the bare phase has no limit. Each coefficient of the retained section is accumulated with local moments $\langle u|E_j|u\rangle$ and $\langle u|E_j S|u\rangle$. This uses only the first column of the full Toeplitz covariance. The prescription also works for degenerate eigenspaces. It avoids selecting a particle/hole branch by subtracting an approximate occupation from one.

The finite sections $D_L\oplus0$ converge to $D$ in norm. Polynomial approximation of the two continuous functions on the compact spectral interval gives norm convergence of the weighted integrands at each fixed time. The convergence is uniform in $k$ at fixed $s$ for these three gapped parents. It gives no rate uniform in time. Removing $\eta\le\eta_0$ from the **exact** spectral measure changes either doubled quarter kernel by at most $2\sqrt{\eta_0}$ times the unresolved local weight. The independent boost calculation also measures the ordinary kernel, whose multiplier lacks this suppression.

## Normal truncation

Put $a=m+\cos k$, $b=\sin k$, $A=1+a^2+b^2$, $T=(A+\sqrt{A^2-4a^2})/2$ and $r=a/T$. Then $E^2=T(1+r e^{ik_x})(1+r e^{-ik_x})$. The exact Fourier coefficient of $1/E$ at $d\ge0$ is
$$
 t_d=\frac{(-r)^d}{\sqrt T}\sum_{j\ge0}c_{j+d}c_j r^{2j},\qquad c_j=4^{-j}{2j\choose j}.
$$
In particular $|t_d|\le c_d |r|^d/\sqrt{T(1-r^2)}$. For $d\ge1$ the three Fourier components of the original Hamiltonian give
$\|P_d\|_F\le(\sqrt{a^2+b^2}|t_d|+|t_{d-1}|+|t_{d+1}|)/\sqrt2$.
For each lag $d>L$ at most $d$ omitted blocks enter the Hilbert–Schmidt norm. Since $T\ge1$, $\sqrt{a^2+b^2}\le1+|m|$ and $A/|a|$ is a ratio of affine functions of $\cos k$ on each side of a zero, one can take $\rho=\max_k|r|=1/2,1/2,2/3$ for $m=-1.5,-1,-0.5$. With $Z=[1+(1+|m|)\rho+\rho^2]/\sqrt{2(1-\rho^2)}$ this gives
$$
 \|D-D_L\|\le Z c_L \rho^L
 \sqrt{\frac{L+1}{1-\rho^2}+\frac{\rho^2}{(1-\rho^2)^2}} .
$$
For a transverse periodic Fourier mesh with $N_x\ge4L$, the operator error in the retained blocks is at most $2L Z\rho^{N_x-2L}/(1-\rho^{N_x})$. These bounds control the input Hankel operator. A tiny error in that operator can appreciably change a late modular phase. The numerical resolution masks on $G$ use convergence of the *observable*. [Norm bounds](data/normal_bounds.csv) · [Finite sections](src/hankel.py)

## Fourier quadrature and the signed trace

The uniform twisted meshes sample $k_j=2\pi(j+\theta)/N_y$. Take an inverse FFT and multiply by the signed-displacement twist factor. Save the two **doubled** quarter kernels $X,Z$. The identical boundary orbitals have on-site parity mean $a_0=\langle S\rangle$ and doubled KMS moment $c_0=2\langle |D|\rangle$ (these are integrated over $k$). For the four equally spaced insertions the cyclic Gaussian determinant expands to
$$
 G=4(a_0^2-c_0^2)\operatorname{Re}(X^* Z)
    -4a_0 c_0 (|X|^2-|Z|^2)+|X^2+Z^2|^2 .
$$
Here $G=F-F_d$ and $F_d=(a_0^2+c_0^2)^2$. Evaluate this polynomial directly, and use the same signed site to compute $\Delta F=G(s,y)-G(0,y)$. The terms are quadratic and quartic in the small cross kernels. Subtracting two order-one floating-point determinants can lose the entire signal. [Implementation](src/hp_contour.py) · [Published cyclic determinant](../../src/chiral_modular/dynamics.py)

A separate nonuniform integral splits at the exceptional momenta and maps each subinterval with $k=a+(b-a)[t-\sin(2\pi t)/(2\pi)]$. Its Jacobian vanishes quadratically at each endpoint. The change concentrates nodes where the singular modular phase oscillates and suppresses endpoint contributions to the quadrature error. Only points with at least six nodes per absolute lattice displacement are kept. The raw warped and uniform calculations retain the complex kernels, signed contour and equal-time subtraction. [Warped-grid results](data/warped) · [Long-time rays](data/late)

The batched Hermitian diagonalization costs $O(N_y L^3)$ with $2L$ rows, and transverse coefficient construction costs $O(N_y N_x\log N_x)$. Once local spectral weights are available, $S_t$ times require $O(S_t N_y L+S_t N_y\log N_y)$ Fourier work. The long-time driver streams the eigenvectors and saves only the scalar symbols and selected rays.

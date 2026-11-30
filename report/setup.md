## Model, geometry and measured quantities

We fill the lower band of the two-orbital Qi–Wu–Zhang Hamiltonian
$$
 H(k)=a_x\sin k_x\,\sigma_x+\tau\sin k_y\,\sigma_y+
             (m+\cos k_x+\cos k_y)\sigma_z .
$$
The baseline has $a_x=1,\tau=1$. The reflection has $\tau=-1$ and the deformation has $a_x=0.7$. The atomic control fills the negative eigenstate of $\sigma_z$ at every site. A site has Fock dimension four. The parent is periodic along both axes, at half filling. System size $L_x\times L_y$, lattice spacing one, and natural logarithms apply throughout. For Bloch field $d$, $P_-(k)=(I-\hat d\cdot\sigma)/2$. In our convention $C_{ij}=\langle c_j^\dagger c_i\rangle$, its inverse Fourier transform is the real-space kernel. Selecting sites on both indices gives the actual Gaussian marginal. The minimum band separation is $2\min_k |d(k)|$ on the indicated grid. The primary even grids include the gap minima for the masses studied and the within-phase deformation. A normalized occupied eigenvector at each mesh point supplies the unit-modulus overlaps used in the plaquette Chern calculation.

The entanglement cut is made by keeping $0\le x<W$ and every periodic $y$, with a nonempty traced strip. We distinguish the full parent, the near and far sides of the retained strip, and a separate three-sector disk. We use $j$ for a layer normal to the cut and $y$ for signed tangential separation (the variable called $x$ in the OTOC definition in the brief). “Left cut” and “lower cut” both refer to $j=0$. A parent ground state has trivial modular action on its one-dimensional support, so all dynamical measurements use a reduced state.

The modular conventions are $K=-\log\rho$, $U(s)=e^{-isK}=\rho^{is}$, and $X(s)=U^\dagger X U$. For disjoint $A,B,C$ covering the simulation region we use
$$
\eta=S(AB)+S(BC)-S(B)-S(ABC),\qquad M=S(A)+S(C)-S(AC).
$$
For the primary dynamics, evolve the source $O_0$ and use the same local parity $B_y$ translated along the cut. A single-orbital parity is $1-2n$; the two-orbital onsite parity is their product. Rotations of the local single-particle basis preserve Hermiticity, unit norm and even fermion parity. For $X=O_0(s)$ define
$$
 F=\mathrm{Tr}(\rho^{1/4}X\rho^{1/4}B_y\rho^{1/4}X\rho^{1/4}B_y),\quad
 Q(X)=\mathrm{Tr}(\rho^{1/2}X\rho^{1/2}X),\quad
 \mathcal G=F-Q(X)Q(B_y).
$$
We use $G$ as shorthand for this fixed-source connected contour where the convention is labeled. Translation sends the alternative moving-probe convention to the same map at $-y$. The stationary two-point product is $F_d=Q(O_0)Q(B_y)$. Tables and plots retain $F-F(0,y)$ as a separate test of time dependence. The reduced-state logarithm and the logarithm of an actual smaller marginal generate different unitaries; the measured truncation error is the Hilbert–Schmidt norm of their difference on the probe, sandwiched between global $\rho^{1/4}$ factors. All projected generator constants cancel out of conjugation.

The work addresses free, number-conserving Gaussian states and the ordinary geometric circuit cost for a specified finite Fock-space target. The baseline model, both chiralities, an explicit reflection, a trivial insulator, an atomic control, a gap-preserving hopping change, six further masses and seven noise strengths are represented in the data. The long-time and largest-width scans concentrate on $m=-1$. The full parameter index records the different coverage of each setting.

### Computational recipes

The following pseudocode specifies the four primary measurements. Here `restrict` selects the orbitals of every listed site, `entropy` sums binary entropies, and `contour(q, ...)` evaluates the bounded low-rank determinant on the specified global covariance.

```text
Buffered information
  Select A, its intradomain neighborhood AB, and C = R minus AB.
  Read entropies of AB, BC, B, R for CMI and of A, C, AC for MI.
  For one-site deep tails, difference the conditional entropy increments
  using the two resolvents on A, then check by eigenvalue interlacing.

Fixed-source contour
  Diagonalize the x-strip covariance for each tangential momentum.
  Express the source orbital columns u in that eigenbasis.
  Multiply by exp(+i s h), Fourier translate the fixed target v.
  F = contour(4, u(s), v, u(s), v).  Subtract Q(u) Q(v) to get G.

Marginal flow
  Diagonalize restrict(C_R, AB), apply its modular phase to u on AB.
  Embed those columns by zero into R and evaluate all contours with C_R.
  E squared = Q(full) + Q(local) - 2 Re contour(2, full, local).

Disk response
  Diagonalize restrict(C_D, AB) and restrict(C_D, BC) separately.
  Embed both spectral logarithms in D and contract i tr C_D [h_AB,h_BC].
  Evolve C_D by the embedded AB unitary; difference S(BC) at +/-ds.
```

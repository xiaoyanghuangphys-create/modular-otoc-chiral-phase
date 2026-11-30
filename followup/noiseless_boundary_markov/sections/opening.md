# Does a noiseless Chern-insulator boundary have finite Markov length?

**Straight entanglement cuts in the two-orbital Qi–Wu–Zhang model**

Research report · 29 November 2026 · entropies in nats

## Findings

**Yes at fixed width. Two half-plane representatives have infinite length, and the generic case is open.** In the isotropic Chern phase, every mass $-2<m<-1$ has exponential mutual information (MI) and conditional mutual information (CMI) on each fixed-width strip, with a common length for all finite cores on that strip. The proof gives system-size-independent tangential bounds and explicit width dependence. It does not bound the lengths as the width grows. At $m=-1.5$ the matched data are consistent with a width-independent length. Existence of even one noiseless chiral representative with a uniform two-dimensional length remains open.

**A negative result holds in the actual half-plane.** At $m=-1$ and $m=-0.5$, one site on the boundary suffices to rule out every exponential CMI envelope, both in the half-plane and on infinite strips of width at least two. An isolated momentum with a deterministic covariance cluster carrying boundary weight forces a nonanalytic local spectral function. Exponential CMI would make it analytic. The same argument excludes decay faster than every inverse power. A width-one strip, an atomic product state and an endpoint carried away from the core illustrate why the hypotheses matter. The result distinguishes models with the same Chern number. It does not determine the exact power of the observed decay.

**Matched numbers.** At width 64 on the same $192\times240$ parent and buffer radius 40, the CMI is $7.35\times10^{-11}$ for $m=-1$ and $1.65\times10^{-8}$ for $m=-0.5$. For $m=-1.5$, direct resolvent subtraction is below its numerical resolution. An independent evaluation of an upper bound gives $7.69\times10^{-13}$ there and $7.69\times10^{-13}$ on a $256\times336$ parent after rounding. Independent lower bounds for the two exceptional masses are $5.11\times10^{-12}$ and $1.57\times10^{-9}$. These evaluations distinguish the models even after the generic direct estimate loses precision. The inequalities are analytic. Their reported numerical evaluations use doubles and quadrature. They bound finite tori, with finite-size variation measured separately.

**Chirality survives rapid decay on the measured window.** The $m=-1.5$ candidate has Chern number $+1$, disk modular commutator $1.04719754$ at radius 12 and $1.04719755$ at radius 15, close to $\pi/3$. Its regulated parity signal at modular time 12 peaks 12 sites along the negative boundary direction. Reflecting the Hamiltonian or measuring on the opposite cut reverses the direction. By time 768 the peak has propagated to $y=-700$ and fallen to about $0.00408$. A late ridge and a crossing of a fixed signal threshold answer different questions.

## Model, partitions and limit order

With lattice spacing one and a periodic pure lower-band-filled parent, we use
$$
 H(k)=a_x\sin k_x\,\sigma_x+\tau\sin k_y\,\sigma_y+(m+\cos k_x+\cos k_y)\sigma_z,\qquad
 P_-(k)=\tfrac12(I-H(k)/|d(k)|).
$$
The covariance convention is $C_{ij}=\langle c_j^\dagger c_i\rangle$. Restrict rows and columns of the Fourier transform of $P_-$ to obtain the actual marginal. Each physical site has two complex orbitals and Hilbert dimension four. Observables are parity even. Unless specified $a_x=\tau=1$ and no noise is applied. The sign of the Chern number uses the occupied plaquette convention in the code. All primary negative masses have Chern number $+1$. Reflection changes its sign. The positive-mass controls and atomic projector have Chern number zero.

The direct gaps for $m=-1.8,-1.5,-1.2,-1,-0.5$ are respectively $0.4,1,1.6,2,1$. The controls $2.2,2.5,2.8,3$ match the first four gaps. The model table also records the fine scan across $-1$, two anisotropies for each of $-1,-1.5$, three reflections, and the product state $H=\sigma_z$. Minimizing $|d|^2$ over $\cos k_y$ takes its minimum at an endpoint since the expression is affine there. Minimize the resulting quadratic on $[-1,1]$ in $\cos k_x$. This exact gap and the independent $100^2$ mesh check resolve, for example, the slightly off-grid minimum $0.999608$ at $m=-1.5,a_x=0.7$. [Gap and Chern inventory](data/models.csv)

Let $A$ be the marked core, $X=AB_\ell$ its intrinsic graph ball of radius $\ell$ in the retained domain $R$, and $C=R\setminus X$ its **entire** exterior. Measure $M_\ell=I(A:C)$ and $\eta_\ell=I(A:C\mid B_\ell)$. The default core is one edge site. At fixed strip width $W$ we first take the transverse parent and tangential circumference large, allowing $\ell$ eventually to span the strip. For the half-plane the exterior is exhausted at each fixed $\ell$, with $W>\ell+\mathrm{depth}$ and room in both periodic directions, before $\ell$ increases. With one common parent and identical $X$, adding exterior sites increases CMI by the chain rule. Changing the periodized parent also changes its local covariance. An observed small size change does not upper-bound the infinite-exterior remainder. The pure-parent partition has a complete shield. A disk with boundary core probes curvature and lattice placement. The adjacent-sector disk used for the modular commutator is described separately.

![Lattice partitions in normal and tangential coordinates. The fixed strip eventually has a buffer reaching its far cut. The wide-strip calculation retains an exterior beyond the buffer in both directions.](figures/partition_geometries.png)

## Disk chirality and its entropy response

The parent has a positive direct gap and no physical edge. We use the Berry connection $i\langle u|\partial_k u\rangle$, positively oriented $(k_x,k_y)$ plaquettes, and the negative phase of the loop of forward occupied-band overlaps. For the real-space disk, $x$ points right and $y$ up. Label the three sectors $A,B,C$ clockwise. For a reproducible dividing ray, subtract 0.163 radians from each polar angle, reduce modulo $2\pi$, and assign the successive counterclockwise thirds to $C,B,A$. The main circle is centered at $(L/2+1/2,L/2+1/2)$. These choices fix both independently measured signs. Exchanging $A$ and $C$ reverses the commutator.

![The disk uses adjacent sectors with the exterior traced out. On the strip, blue-green is the one-site core, orange its graph buffer of width three, and violet the entire remaining cylinder. Gray sites are traced out. The strip panel shows a local window along the periodic tangent.](../figures/chirality_geometries.png)

For gauge-invariant Gaussian states, diagonalize each restricted one-particle covariance $C_X$, with eigenvalues $\nu$. The Fock density factors into independent Bernoulli occupations. Thus $S(X)=\sum h_2(\nu)$ in nats, $h_X$ has eigenvalues $\log(1-\nu)-\log\nu$, and $K_X=d\Gamma(h_X)+\mathrm{constant}$. Embedding $h_X$ by zero outside $X$, the Lie algebra identity $[d\Gamma(h_1),d\Gamma(h_2)]=d\Gamma([h_1,h_2])$ gives
$$
J=i\,\mathrm{tr}\,C_D[h_{AB},h_{BC}]
  =-2\,\mathrm{Im}\,\mathrm{tr}(C_Dh_{AB}h_{BC}).
$$
Algorithmically, select the disk covariance from the inverse Fourier transform, diagonalize its two overlapping principal submatrices, embed their spectral logarithms, and contract the trace. With $n$ disk orbitals the work is cubic and memory quadratic. Only the generator logarithm is capped. For the independent entropy-response test, conjugate $C_D$ by the embedded $e^{-ish_{AB}}$, restrict the result to $BC$, and difference its entropies at $\pm\Delta s$. For faithful marginals, differentiating $S(BC)$ gives $\mathrm{Tr}\,K_{BC}(-i[K_{AB},\rho_D])=J$. For a two-sided differentiable positive marginal arising from a finite Hamiltonian, its zero eigenvalues acquire at most order $s^2$ weight, which contributes zero first derivative to $-t\log t$. This explains use of the support derivative at a fixed finite extension. Cutoff convergence and time-step convergence are separate checks.

| Parent model | Chern | Direct gap | $J$ at radius 12 |
|---|---:|---:|---:|
| $m=-1$ | +1 | 2 | 1.0471973150 |
| $m=+1$ | −1 | 2 | −1.0471973150 |
| $m=-1$, reflected $k_y$ | −1 | 2 | −1.0471973150 |
| $m=-1$, $0.7\sin k_x$ | +1 | 1.4 | 1.0471962819 |
| $m=+3$ | 0 | 2 | −0.0000000212 |
| Atomic projector | 0 | 2 | 0 |

On a $48\times48$ torus the $m=-1$ discrepancy from $\pi/3$ falls from 0.08728 at radius two to $2.36\times10^{-7}$ at radius 12. At fixed radius eight the results are 1.0471855873, 1.0471859024 and 1.0471859010 for $L=24,32,48$. At $L=48$, stretching the radius-eight mask by 12% in $x$ while shrinking it reciprocally in $y$, rotating the sectors, and shifting the center within a unit cell give a range 1.04717677–1.04719058. Translating by an integer site in both directions preserves the result. At radius ten for $m=-1$, clipping the logarithm at $10^{-8},10^{-11},10^{-14}$ gives 1.0471953221, 1.0471955332, 1.0471955335. The $10^{-11}$ calculation clips 254 endpoint occupations across the two overlapping marginals. These numbers quantify stability for this expectation alone.

![Clockwise disk commutator and absolute deviations from the signed topological prediction. A finite disk in the trivial insulator can have a small nonzero response. The disk radius and the torus size are independent controls.](../figures/disk_chirality.png)

At radius four $J=1.04371017931$ for $m=-1$. The central-derivative errors are $6.22\times10^{-8},5.68\times10^{-9},5.90\times10^{-10},9.87\times10^{-11}$ at steps $0.01,0.003,0.001,0.0003$. A generic noncommuting four-mode check calculates the density and its two marginals on Fock space. It gives $J=0.0619835833696300$, within $6.0\times10^{-16}$ of the one-particle trace, and the swapped-order residual is $1.5\times10^{-16}$.

A separated test on a $W=6,L_y=24$ cylinder uses either the single boundary site or the three-site core $\{(0,0),(1,0),(1,1)\}$ inside graph buffers $\ell=1,\ldots,5$. The largest $|J|$ for the bent core is 0.02789 at $\ell=1$ with CMI 0.39063. The supplied Theorem 2 gives 63.09 there using $d_*=64$. Across all 60 tests the largest ratio to the bound is 0.000442. The raw CMI and the $5\times10^{-9}$ numerical allowance used in this finite-grid comparison are recorded separately. The large disk-sector signal and the small separated response concern different partitions of the same type of parent state.

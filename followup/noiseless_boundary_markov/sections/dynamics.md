## Chirality and directional modular propagation

The isotropic $m=-1.5$ candidate combines a strictly faithful fixed-width strip with a nonzero disk modular commutator and directed real modular-time propagation. These measurements involve distinct marginals of the same noiseless ground state. The disk includes three adjacent sectors and probes the bulk chiral response. The cylinder calculation uses its own reduced density operator.

### Disk commutator and entropy response

The torus disk is centered halfway between sites in both coordinates, with the baseline sector angle 0.163 radians and clockwise $A,B,C$ sectors of $120^\circ$. Diagonalize the actual $AB$ and $BC$ covariances, form their one-particle logarithms with symmetric occupation cutoff, embed each into the whole disk, and evaluate $-2\operatorname{Im}\operatorname{tr}(C_D h_{AB}h_{BC})$. Independently evolve $C_D$ by $e^{-is h_{AB}}$ and difference $S_{BC}(s)$ symmetrically. The integer $C$ comes from Berry-link plaquettes of the occupied band. The comparison to $\pi C/3$ uses the gapped ground state, the adjacent-region disk and the chosen orientation.

| Ground state | Mesh gap | $C$ | $J$ at radius 12, $48^2$ |
|---|---:|---:|---:|
| $m=-1.5$ | 1 | +1 | 1.047197544 |
| $m=-1$ | 2 | +1 | 1.047197315 |
| $m=-0.5$ | 1 | +1 | 1.047170400 |
| $m=-1.5$, reflected | 1 | −1 | −1.047197544 |
| $m=-1.5$, $a_x=0.7$ | 0.99973 | +1 | 1.047197123 |
| $m=-1.8$ | 0.4 | +1 | 1.044182501 |
| $m=-1.2$ | 1.6 | +1 | 1.047196387 |
| $m=2.5$ | 1 | 0 | $-3.78205\times10^{-5}$ |
| $m=3$ | 2 | 0 | $-2.12494\times10^{-8}$ |

For $m=-1.5$, $J=1.043915206$ at radius 4, and the entropy derivative at step $10^{-3}$ is 1.043915209. At step $3\times10^{-4}$ the discrepancy is $8\times10^{-12}$. At radius 12, $J$ differs from $\pi/3$ by $7.6\times10^{-9}$ with cutoff $10^{-11}$. Changing the cutoff to $10^{-8}$ or $10^{-14}$ changes $J$ by $2.5\times10^{-7}$ or $3.2\times10^{-10}$. Increasing the parent from $48^2$ to $64^2$ changes the default radius-12 result by $6.0\times10^{-13}$; the radius-15 result on $64^2$ is 1.047197550. Dependence on disk size is appreciably larger near the phase boundary, exemplified by $m=-1.8$. Exact A1 in the disk construction would preclude this nonzero limiting response. A bound on approximate A1 or on a microscopic boundary CMI addresses a different statement.

### Regulated boundary maps

At the cut $x=0$ the orbital-1 parity at $y=0$ evolves under the true compressed covariance. Write $h=\log[(1-C_R)/C_R]$, evolve its one-particle vector by $e^{ish}$, and evaluate the two- and four-insertion contours as rank-two and rank-four determinants, respectively. Translation along the cylinder evaluates all targets by a tangential FFT. For the rank-one pure parent the quarter-power insertions project each expectation onto the same vector and the connected contour vanishes identically. The raw marginal maps retain $F,s,y,Q$, the disconnected baseline $Q^2$, signed $G=F-Q^2$, its magnitude and the temporal change $F(s,y)-F(0,y)$. The bounds below use unit-norm parity probes. Increasing $y$ is the positive lattice tangent. Translating the evolving source to $y$ and placing the static target at zero reflects the reported displacement.

![Signed regulated boundary OTOCs at equal geometry. Color clips outside the displayed symmetric range.](figures/dynamics_maps.png)

At $s=12$, $W=10$, $L_x=64$ and $L_y=256$, the $m=-1.5$ ridge peaks at $y=-12$ with $G=-0.036323$. The opposite cut and the reflected parent put the same peak at $y=+12$. After reflecting $y$, the maximum map discrepancies for opposite cut and reflected parent are $1.74\times10^{-11}$ and $1.36\times10^{-11}$. The $m=-1$ and $-0.5$ ridges peak at $-14,-8$ with $G=-0.031504,-0.013160$. The same-Chern deformation $a_x=0.7$ peaks at $-15$ with $G=-0.015148$. The gap-matched trivial control has peaks at $+7$ and $-7$ of magnitudes 0.010724 and 0.001881. Probe choice also changes the ridge. For $m=-1.5$ the $+\sigma_y$ orbital peaks at $-27$ with $G=-0.023960$, while the $-\sigma_y$ orbital has a much smaller peak $+0.000737$ at $-12$. Neither the strength nor directional asymmetry alone quantifies topology.

At $s=12$ the candidate's peak remains at $-12$ for $W=10,16,24$; magnitudes are 0.036322685, 0.036324790 and 0.036324791. At fixed $W=10$ the change from $L_y=128$ to 512 is below $2.3\times10^{-10}$ at that peak, and changing $L_x=32$ to 64 at $L_y=256$ changes it by $2.5\times10^{-9}$. Replaying the original $32\times256$ map on the 25 common time rows gives exactly the archived $F,Q$ values in this environment. The maximum imaginary residual of any new $F$ map is $3.7\times10^{-17}$.

### A moving maximum can outlive its fixed threshold

Each signed direction is searched separately on $1\le |y|\le L_y/4$. A radius is the largest coordinate whose magnitude exceeds the chosen absolute threshold. Empty entries mean no crossing in the search window. The archive includes both the $|G|$ and temporal-change definitions, each at 0.005, 0.01, 0.02 and 0.04. The late candidate run uses $L_x=64$, $W=10$, $L_y=4096$.

| $s$ | Ridge $y$ | Peak $\lvert G\rvert$ | Radius at 0.005 | Radius at 0.01 | Radius at 0.02 |
|---:|---:|---:|---:|---:|---:|
| 32 | −30 | 0.026129 | 77 | 33 | 31 |
| 64 | −60 | 0.017799 | 70 | 63 | — |
| 128 | −118 | 0.012307 | 126 | 119 | — |
| 256 | −235 | 0.007904 | 236 | — | — |
| 384 | −351 | 0.006298 | 352 | — | — |
| 512 | −467 | 0.005197 | 468 | — | — |
| 640 | −584 | 0.004568 | — | — | — |
| 768 | −700 | 0.004082 | — | — | — |

![Disk convergence, ridge versus fixed crossings, and late peak amplitude. The horizontal dashed lines are the four thresholds.](figures/dynamics_convergence.png)

The last sampled 0.01 crossing is at $s=176$; it is missing from $s=192$ onward. Linear fits to the ridge give slopes $-1.000$ at $s=4$–12, $-0.91190$ at 64–256, and $-0.90917$ at 128–768. The latter fit has maximum position residual 0.49 sites. A descriptive log-log amplitude fit on 128–768 has slope $-0.610$. These finite windows do not identify an asymptotic decay law. At $s=768$, raising $L_y$ from 4096 to 8192 leaves the ridge at $-700$ and changes its magnitude by $2.6\times10^{-11}$. Raising $W$ to 16 at $L_y=4096$ changes the amplitude by $1.1\times10^{-7}$. At $L_y=2048$ the main ridge eventually leaves the conservative $L_y/4$ window; the missing outer branch in those rows is a geometric limitation. For the $W=24$ band nearest zero with largest $x=0$ weight, a centered difference at $k=\pm2\pi/1024$ gives $dh/dk=2.48480$. The sign in the fixed-source FFT makes its central-branch velocity $-2.48480$. Its magnitude corresponds to a faster feature that can influence early threshold radii; the dominant late peak moves more slowly. Reflection changes the central-branch velocity to $+2.48480$.

For a rank-one source, let $w_j=|u_j|^2\sqrt{p_j(1-p_j)}$ and $w=\sum w_j$. Changing arbitrary phases of capped modes changes $F$ by at most $2\sqrt{8a(2w-a)}$, $a=\min(w,2\sum_{\rm capped} w_j)$. This follows from the weighted parity norm and includes exactly deterministic modes with zero weight. At $s=12$ the candidate's $10^{-11}$ guard is $4.28\times10^{-5}$; changing to $10^{-14}$ changes its peak by $6.8\times10^{-9}$. An independent, direct four-insertion determinant at three late points uses separately computed occupied and empty factors. It takes the small probabilities from squared singular values on each side and uses a Hermitian diagonalization in the middle. Its smallest nonzero particle and hole occupations are both $5.0\times10^{-20}$ on this finite strip, its basis-unitarity residual is $1.02\times10^{-14}$, and the band-completeness residual is $7.8\times10^{-16}$. At $s=768$, $y=-700$, the resulting $G=-0.004082017042$ at cutoff $10^{-29}$, with no capped modes; the primary FFT gives $-0.004082016968$ at $10^{-11}$. Precision checks refer to the supplied finite covariance and are empirical double-precision comparisons.

### Actual marginal-flow error and a finite circuit witness

For the small cylinder ($24\times32$, $W=6$), diagonalize each actual graph-ball marginal, evolve the same local parity there and embed it in the full cylinder. For the difference $Z=O_R(s)-O_{AB_\ell}(s)$, evaluate $E=\|\rho_R^{1/4} Z\rho_R^{1/4}\|_2$ by three two-insertion contours, storing the raw signed $E^2$. The direct whole-exterior CMI supplies the input to Theorem 3. At $s=1$ the candidate yields the following results.

| $\ell$ | CMI | $E$ | Theorem 3 ceiling |
|---:|---:|---:|---:|
| 2 | 0.0228827 | 0.102468 | 2 |
| 4 | 0.000751190 | 0.019966 | 2 |
| 6 | $3.27976\times10^{-5}$ | 0.005793 | 1.094917 |
| 8 | $1.92302\times10^{-6}$ | 0.001616 | 0.558378 |

The full grid includes $s=0,0.25,1,4$, two signed targets and three controls. At positive times all computed weighted errors lie below their ceilings. At $s=0$ the exact error vanishes and raw squared errors range from $-2.22\times10^{-16}$ to $2.22\times10^{-16}$. At $\ell=8$, the candidate errors for $s=0.25,4$ are 0.0002456 and 0.14967. Since the fixed-width candidate has exponential CMI, its analytic strip covariance margin also permits exponential static clustering for the target: the purification's scalar functions are analytic on its spectral interval, and exponentially accurate polynomials of the spatially decaying covariance give exponential tails. Under the regularized-velocity theorem's hypotheses one then has $v_B^{\rm reg}\le2\pi\xi_M$ with the corresponding strip constants. The half-plane candidate has no established uniform $\xi_M$. The sampled peaks and threshold crossings do not determine $v_B^{\rm reg}$.

As a finite-instance check, the archived Gaussian purification algorithm evaluates a uniform static correction for all even exterior contractions. For the candidate at $W=10$, $64\times4096$, the doubled-Slater overlap for a target-centered ball of radius strictly less than eight is 0.99999944543, yielding $\chi(8)=0.001110181$. A nearest-neighbor circuit of depth $D$ approximating the modular unitary in ordinary operator norm to $\epsilon$ would imply $|G|\le8\epsilon+\chi(8)$ whenever $|y|-D\ge8$. At $s=192$, $y=-176$, $\epsilon=0.001$, the SVD determinant gives $|G|=0.009394234$, leaving margin 0.00028404 after the static term, $8\epsilon$, and the old $10^{-8}$ numerical allowance. This gives the numerical finite-instance witness $D\ge169$. At $s=768$, $y=-700$, $\epsilon=0.00025$, the same calculation gives $D\ge693$, margin 0.00097183. Both retain positive margins with the larger $10^{-11}$ phase cap and its analytic guard. These are range-one, full-space circuit-depth witnesses under the stated numerical allowance, without machine-verified interval enclosures. A modular-oracle query cost would require additional assumptions.

The disk and exact-marginal calculations and the raw maps are reproducible via `scripts/dynamics_candidate.py`; `scripts/plot_candidate_dynamics.py` regenerates the figures, band velocities and window fits; `scripts/check_candidate_phase.py` regenerates the independent phase and depth checks. Tables and raw arrays are in `data/dynamics_*`. The full primary run, including compression of all five signal fields, took 41.5 seconds with one BLAS thread in Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1. A separate `--smoke` run exactly reproduced all 32 overlapping weighted-error rows.

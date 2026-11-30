# Physical-temperature probes that select the individual momenta

A smooth sum of local densities restricts the momentum *transfer* in a bilinear. To select both fermionic momenta, we also tested a pair of compactly supported wave packets. They give a signed channel count in a calibrated free-fermion model at the physical modular temperature. The calibration can miss a topological sector or receive a fractional contribution if the probe couples unequally to branches. [Prediction recorded before this scan](predictions.md)

## Definition and one-branch calibration

On sites $j=0,\ldots,\ell-1$ let $u_j=(j+1/2)/\ell$. Normalize $\sin^2(\pi u_j)$ and its derivative profile $\sin(2\pi u_j)$ to unit Euclidean norm, orthogonalizing the latter against the first. Extend both by zero beyond the interval. The first profile has a continuous first derivative across the endpoints and the second is continuous there. Tensor their common on-site spinor with the leftmost transverse row. We determined the spinor from the weight of the $m=-1,W=2$ low-energy doublet at $p=10^{-4}$; it agrees with $(1,i)/\sqrt2$ in the original basis. We keep this physical spinor and the same intervals under reflection and for every control. If $V$ is the resulting isometry from two modes to one interval, use
$$
h_{\rm pkt}=\frac{V^\dagger\sin(p)V}{\lambda_\ell},\qquad
\lambda_\ell=\lambda_{\max}(V^\dagger\sin(p)V)>0 .
$$
The two eigenvalues are $+1,-1$. We insert the centered many-body bilinear $X=d\Gamma(Vh_{\rm pkt}V^\dagger)-\langle d\Gamma(Vh_{\rm pkt}V^\dagger)\rangle$ in $A$; $Y$ is the identical translate into $C$. The spectral normalization compensates the $1/\ell$ of a kinetic operator in this momentum window. In the continuum profile normalization $\ell\lambda_\ell\to2\pi/\sqrt3$. The physical operator kernel has both endpoints inside its interval. This is a nonlocal compression of the linear kinetic energy onto two designated orbitals. A local energy-density probe integrates many independent thermally occupied modes and has a different fourth cumulant. [Local-density CFT calibration](cft.md)

The calculation uses the modular Hamiltonian of the whole infinite strip, approximated on momentum grids. There is no change in temperature. Write $v_0>0$ for the independently measured slope of the left, unreflected branch. At $m=-1,W=2$, fitting the edge-weighted crossing at $p=\pm10^{-4}$ and $\pm 2\,10^{-4}$ gives $v_0=1.999999993$ and $1.999999973$. Use $D=(k+1)\ell$ and $s_\pm=\mp D/v_0$ for the two directions. The sign follows from $X(s)=\rho^{-is}X\rho^{is}$ and the target placed to the right. With this convention the unreflected QWZ parent has $c_-=+1$. [Independent parent invariant](../../data/parameter_summary.csv)

For a branch $\epsilon(p)=vp+O(p^2)$ with unit selected-spinor spectral weight as $p\to0$, the two packets have momentum width of order $1/\ell$. Their reduced covariance and their half-KMS propagation factors both tend to $I_2/2$. At $s=-D/v$ the cross-interval phase $e^{-iDp-is\epsilon(p)}$ tends to one at each fixed rescaled momentum $p\ell$. Tails outside the rescaled momentum window have vanishing total weight as that window is increased. On the reversed ray the rescaled translation instead separates the packets by $2(k+1)$ widths, so their limiting overlaps are zero by compact support.

At perfect alignment the two orthogonal modes are independently occupied with probability $1/2$. In the eigenbasis of $h_{\rm pkt}$ the centered probe is $n_1-n_2$, with probabilities $1/4,1/2,1/4$ of $+1,0,-1$. Its variance and fourth moment are both $1/2$, and its fourth cumulant is $-1/4$. Thus $Q\to1/2$, the fully connected cumulant $K_4/Q^2\to-1$, the crossed pairings $P/Q^2\to2$, and the full quarter-regulated four-point $F/Q^2\to2$. On the opposite ray $K_4/Q^2,P/Q^2\to0$, with $F/Q^2\to1$. The centered many-body operator norm tends to one in this calibration. These are ballistic-time statements. [Flow bounds and norm conventions](theorem.md)

## Lattice results

| $\ell$ | $Q$ | Aligned $K_4/Q^2$ | Aligned $P/Q^2$ |
|---:|---:|---:|---:|
| 8 | 0.382491 | −0.822151 | 0.255232 |
| 32 | 0.488206 | −0.976509 | 1.883289 |
| 128 | 0.499208 | −0.998402 | 1.996138 |
| 512 | 0.499950 | −0.999900 | 1.999785 |
| 2048 | 0.499997 | −0.999994 | 1.999987 |

These values are for $m=-1,W=2,k=1$. At $\ell=2048$ the aligned $K_4/Q^2$ rounds to $-0.999994$ for all three $k=1,2,4$. The opposite and static values are negligible on the scale of this signal. Reflection exchanges the two rays. Repeating the unreflected case at $W=4$ gives the same six-decimal aligned cumulant at $\ell=2048$. The finite $ABC$ marginal has its own modular generator. [Whole-strip data](data/packet_fine.csv) · [Finite-ABC packet measurements](data/open_packet.csv)

The same-Chern isotropic $m=-1.5,W=2$ state has a gap at the chosen $p=0$ crossing, with positive single-particle entanglement energy about $0.1972$. Its aligned $K_4/Q^2$ at $k=1$ goes from $-0.695$ at $\ell=32$ to $-0.0201$ at 128, $-3.41\,10^{-6}$ at 512 and $-1.92\,10^{-10}$ at 2048. The half-KMS variance still approaches about 0.441. At this momentum the gapped branches have zero first derivative, and their packets do not translate onto the prescribed destination at $s=-D/v_0$. The trivial $m=2.5,W=2$ parent gives negligible cumulants on both rays at large $\ell$. Thus the packet diagnoses the resolved, weighted low-energy channel of a particular strip and momentum. In applying a count calibration one must first establish which crossings the probes see. [Control data](data/packet_fine.csv)

## Directional counts and hidden channels

Let $D_\pm=K_4(s_\pm)/Q^2$, where the total half-KMS $Q$ is measured with the sum probe. For $N=N_++N_-$ independent complex-fermion branches with equal coupling and a common speed magnitude, connected cumulants add, and $Q=N/2$. The two limits are $D_\pm=-N_\pm/N^2$. This suggests the readout
$$
\widehat N_\pm=-\frac{D_\pm}{(D_++D_-)^2},\qquad
\widehat c=\widehat N_+-\widehat N_- .
$$
Only the two measured directional cumulants enter this estimate. The input number of branches appears in the comparison with the known phase. The calibration applies when all branches are captured, their speeds and kinetic normalization are matched, and each chiral complex fermion contributes one unit. Applying it when both signals vanish is ill-conditioned. It gives no fractional or interacting calibration from the two-mode Bernoulli distribution.

The following checks use direct sums of the one-body contour matrices and sources followed by the full Wick contraction. The reflected copy has the same fixed physical probe and opposite entanglement velocity.

| Copies and probe weights | Known $c_-$ | $\widehat c$, $\ell=512$ | Inferred total |
|---|---:|---:|---:|
| $+$ | 1 | 1.00010 | 1.00010 |
| $-$ | −1 | −1.00010 | 1.00010 |
| $+,+$ | 2 | 2.00020 | 2.00020 |
| $+,-$ | 0 | 0.00000 | 2.00020 |
| $+,+,-$ | 1 | 1.00010 | 3.00030 |
| $+,+$, weights $1,1/2$ | 2 | 1.47074 | 1.47074 |
| $+,-$, weights $1,0$ | 0 | 1.00010 | 1.00010 |

For two positive-velocity copies coupled with weights $(1,1/2)$, the limiting readout is $(\sum_j g_j^2)^2/\sum_j g_j^4=25/17$. The hidden-counterpropagating-partner case shows that a zero-net-charge stack and a one-branch state can yield the same measured OTOC. A finite overlap with stress on the probed side therefore does not determine a bulk invariant by itself. [All stack measurements](data/packet_stacks.csv)

## Computation and precision

Compute the twisted Fourier transforms $\Phi_\alpha(p)$ of the two fixed profiles with $1/\sqrt{N_y}$ normalization. Use the projected spectral weight of the selected spinor on the left row to sum the particle and hole factors at each contour separation. Contract each momentum kernel against $\Phi_\alpha(p)^*\Phi_\beta(p)$ and, for separated probes, the prescribed translation and modular phases. This leaves $2\times2$ contour lines independent of interval volume. Centering removes the one-cycles, and the six oriented four-cycles give the connected fourth cumulant directly. We separately checked the discrete normalization $\sum_p\Phi_\alpha^*\Phi_\beta=\delta_{\alpha\beta}$. The half-KMS and four-point computations include every band and sampled momentum. No spectral-energy cutoff is applied to the full state.

From the repository root run:

~~~sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 followup/extended_boundary_otoc/packets.py
python3 -m pytest -q tests/test_extended_packets.py
~~~

The base mesh has $(N_x,N_y)=(48,16384)$ and the production mesh $(96,32768)$ with different tangential twists. A third $(112,65536)$ mesh checks all five models/reflections at $\ell=2048$. Across 375 common base/fine points the maximum absolute changes are $3.1\times10^{-14}$ in $Q$, $2.4\times10^{-11}$ in $K_4/Q^2$ and $5.3\times10^{-11}$ in $P/Q^2$. Across the 45 deep/fine comparisons the corresponding maxima are $2.8\times10^{-14}$, $4.5\times10^{-16}$ and $7.2\times10^{-13}$. Tiny opposite-ray values are recorded signed; their precise relative accuracy is immaterial to comparison with the order-one aligned response. An ideal translating half-filled chain with disjoint translated packets provides an independent geometry, Wick and direct-sum regression. [Implementation](packets.py) · [Coarse mesh](data/packet_coarse.csv) · [Deep check](data/packet_deep.csv) · [Mesh differences](data/packet_grid_check.csv) · [Regression](../../tests/test_extended_packets.py)

## Whole-exterior MI, complete shields and disk controls

The one-particle correlation across the partition gives both an upper and a lower control on the MI. Write $T=C_{A\cup C}$, $a=T_{AA}$, $V=T_{CA}$ and $r=2|A|$. Let $T_0=a\oplus T_{CC}$. In natural logarithms $-h''(x)\ge4$ for the binary entropy. Concavity of $\operatorname{tr}[h(T)+2T^2]$ applied to $T$ and its conjugate by $I_A\oplus(-I_C)$ gives
$$
 I(A:C)=\operatorname{tr}[h(T_0)-h(T)]\ \ge\ 4\|V\|_F^2 .
$$
The perturbation has rank at most $2r$ and trace norm $2\|V\|_1$. Interlacing bounds the absolute spectral counting-function difference by $2r$, and its integral is at most $2\|V\|_1$ by the eigenvalue trace-norm inequality. Integrating against $|h'|$, largest near the endpoints, bounds MI by $4r h(\min[1/2,\|V\|_1/(2r)])$. Exponential decay of the parent projector bounds the sum of squared correlations to **all** exterior sites. Since $\|V\|_1\le\sqrt r\|V\|_F$, this proves exponential MI at fixed core for every gapped model here, uniformly in width and exterior size. Every exterior site in the strip and disk geometries used here is also physically separated from the core.

For small MI a sharper upper estimate controls the data. For either particle or hole let $a_s,c_s$ be the corresponding diagonal blocks and $\alpha_s=\lambda_{\min}(a_s)>0$. The block determinant identity expresses MI as an integral over the sum of $-\log\det(I-L_s)$, with
$$
 L_s=(t+a_s)^{-1/2}V^\dagger(t+c_s)^{-1}V(t+a_s)^{-1/2}.
$$
Set $u=2\|V\|^2/\alpha_s$. The Schur complement is at least $tI$ below $u$, and $\|L_s\|\le1/2$ above $u$. Integrating $r\log(1+1/t)$ on the first interval and $2\|V\|_F^2/[t(t+\alpha_s)]$ on the second bounds each sign by
$$
 r[(1+u)\log(1+u)-u\log u]+\frac{2\|V\|_F^2}{\alpha_s}\log(1+\alpha_s/u).
$$
Take the smallest of the summed expression, the rank bound and $2S(A)$. The bounds hold in exact arithmetic. The two bound columns in the CSVs are their floating-point evaluations. An independent MI approximation uses an orthonormal block Krylov basis seeded by the entire $V$. Applying the exterior covariance uses a zero-padded parent Fourier transform with an exterior mask on both sides. Data processing makes the exact projected MI a lower approximation that increases with the nested subspace. The two recorded sizes (8 and 20 blocks), and quadrature orders (8 and 12), test different errors. Integrating down to $t=e^{-36}$ omits at most $2r[(1+t)\log(1+t)-t\log t]$ there. The analytic bracket remains informative when this coarse absolute quadrature allowance exceeds the signal. Close agreement of the two Krylov sizes does not certify the remaining error.

| Mass | Wide-strip MI, radius 20 | Pure-parent MI, radius 20 | Wide-strip MI, radius 40 | Parent MI inverse slope, 20–40 |
|---:|---:|---:|---:|---:|
| −1.5 | $2.46\,10^{-12}$ | $4.92\,10^{-12}$ | $4.51\,10^{-22}$ | 0.892 |
| −1 | $3.71\,10^{-14}$ | $7.40\,10^{-14}$ | $4.93\,10^{-26}$ | 0.731 |
| −0.5 | $5.44\,10^{-9}$ | $1.09\,10^{-8}$ | $1.91\,10^{-15}$ | 1.346 |
| +2.5 | $3.57\,10^{-8}$ | $7.14\,10^{-8}$ | $1.28\,10^{-13}$ | 1.595 |
| +3 | $8.28\,10^{-12}$ | $1.66\,10^{-11}$ | $5.83\,10^{-21}$ | 0.949 |

These are 20-block estimates in nats, with a $192\times240$ parent and $W=64$ for the strip, and a full $96\times144$ torus for the bulk column. At $m=-1$, radius 40, the strip analytic bracket is approximately $[2.56\,10^{-26},1.21\,10^{-23}]$. Deep values describe a finite FFT kernel. The method resolves small correlations without subtracting extensive entropies, until the input Fourier coefficients themselves reach transform roundoff. Equal direct gaps at $-1.5,-0.5,+2.5$ coexist with distinct bulk MI slopes. More decisively, $m=-1$ has a shorter parent MI length on this window than $-1.5$, alongside its provable obstruction to exponential boundary CMI. The bulk MI range alone cannot order the boundary CMI tails. [Matched MI and analytic intervals](data/matched_mi.csv) · [Other widths and circumferences](data/exterior_mi.csv)

![Whole-exterior MI and core-shape controls. The upper panels compare 20-block estimates for a wide strip and a complete pure torus. The fixed-strip panel includes buffers spanning both cuts. The last panel uses dense marginal entropies.](figures/mi_geometry.png)

### Pure parent and reduced interior

For a pure tripartition $ABC$, complementary entropies give $\eta=S(A)+S(AB)-S(B)=I(A:C)$. With $AB$ fixed, restricting the exterior to $C'$ can only reduce CMI, by the chain rule. Every reduced interior ball with its entire parent buffer present inherits the parent exponential bound by this argument. The missing sites of a boundary-truncated ball would belong to the original conditioning system. Tracing them out allows either ordering between the two CMIs.

We evaluated 266 dense rows on a $24\times36$ parent, $W=9$, for the 13 isotropic masses, with one-site boundary and interior cores. Four masses also have a depth-one site, a tangential pair and a bent triple. At $m=-1.5$, radius four, the CMIs for boundary, depth one, depth four, pair and bent triple are $0.000769,0.001011,0.001460,0.001036,0.001495$ nats. The complete-buffer interior example is below its parent value $0.001643$. Across complete-buffer rows the largest reduced-minus-parent CMI is $-5.87\,10^{-5}$ nats. At $m=-1$, radius eight, the cut-truncated edge has $4.69\,10^{-6}$ against $2.12\,10^{-6}$ in the full parent. The parent entropy table uses purity for efficient computation. A small independent test diagonalizes all four unconstrained regions and checks the identity directly. [Geometry and entropy table](data/geometry_controls.csv)

### Disk-boundary transfer test

Digitized disks of radii 5, 8 and 10 on a $48^2$ parent give 120 dense measurements at a rightmost site and one layer inward. In these placements a shortest Manhattan path to each retained site exists inside the disk. At buffer radius six and boundary depth zero the CMI for $m=-1.5$ is $4.09,6.43,5.68$ in units of $10^{-5}$ as the disk grows. At $m=-1$ it is $4.58,5.40,5.63$ in the same units. At $m=-0.5$ it is $6.34,7.81,8.64$ in units of $10^{-4}$. The comparable $-1.5,-1$ values at this radius explain why these disks cannot adjudicate the asymptotic straight-edge difference. Digitization at a tip and finite curvature are appreciable. The adjacent angular sectors used for $J$ are a separate construction. An explicit full Yang deformation family and a growing-radius disk theorem remain open tests. [Disk entropies and partitions](data/disk_buffer.csv)

![Buffered disk CMI for three digitized radii and two microscopic placements. Line style encodes radius and color encodes mass.](figures/disk_buffer.png)

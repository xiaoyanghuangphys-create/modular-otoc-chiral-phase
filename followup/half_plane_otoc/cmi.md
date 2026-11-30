# Conditional mutual information of a half-plane boundary cell

Let the two-orbital cell at $(0,0)$ be $A$. The intrinsic graph ball $S=A B_\ell$ here means all retained cells at graph distance at most $\ell$, including $A$, with $B_\ell=S\setminus A$. It has $(\ell+1)^2$ cells on $x\ge0$. The exterior $C$ contains **every remaining half-plane cell**. For a pure QWZ parent we compute $I(A:C\mid B_\ell)$ in nats. This checks the entropic hypothesis in the geometry of the boundary probe.

## A two-sided finite-section construction

For either covariance band projector $P$ and $t>0$ let $H=t(P+tI)^{-1}$ on the complete lattice. Write $F_S=t[(P_S+tI)^{-1}]_{AA}$ and define $F_R$ similarly for the half-plane $R$. The entropy-increment identity from the previous study gives

$$
 I(A:C\mid B_\ell)=\sum_{P=P_-,I-P_-}\int_0^\infty
 [\log\det F_R(t)-\log\det F_S(t)]\,dt .
$$

The reciprocal of a compression can be bounded on both sides. In one tangential momentum fiber, denote by $L_P$ the scaled resolvent on the first cell of the $W$-cell section to its right. Denote by $D_{1-P}$ the scaled resolvent on the **last** cell of a $W$-cell section ending at the source. Then

$$
 L_P(k,t)\ \preceq\ F_R(k,t)\ \preceq\
 U_P(k,t)=\frac{t}{1+t}D_{1-P}(k,t)^{-1}.
$$

The first inequality is the compression/Galerkin inverse inequality. For the second, use $t(P+tI)^{-1}=(tI+I-P)/(1+t)$ on the full lattice. The restricted inverse on $R$ is the Schur complement of its complementary block in this full inverse. Eliminating only $W-1$ cells to the left subtracts a smaller positive matrix. The resulting two-orbital Schur complement is the inverse of the edge block of the inverse of that finite $(tI+I-P)$ section, giving the formula. Thus the left and right truncations bracket the single boundary in exact arithmetic. Positive order survives the average over tangential momentum and the increasing log determinant. Inversion in $U_P$ is performed **before** the momentum average. The finite parent uses disjoint left and right sections. For an infinite transverse parent the inputs are the transverse Fourier integrals. We estimate their evaluation and the tangential integral by independent meshes.

This bracket addresses the limit in width. Its absolute spread is independent of $\ell$, since it depends only on $F_R$. When the ball fits inside the right section the lower value is itself a physical finite-strip CMI. For a ball extending beyond a narrow section, the lower estimate can be negative. The tables preserve it. At large $t$ we expand $tM=I-uP_{AA}+u^2T$ with $u=1/t$ and compute the finite remainder on both sides of the duality before subtracting. Separate positive band factors supply small particle and hole probabilities on the sections. A real-symmetric dense eigensolve gives the graph-ball core spectral measure, using the archived identical local spectra at three matching radii. On $\log t\in[-48,0]$ each sign uses Gauss–Legendre panels, then an ordinary Gauss rule in $1/t$ to infinity. The omitted low-$t$ interval contributes at most $4e^{-48}(49+e^{-48})$. The LU, SVD, FFT and quadrature results have empirical errors. The finite-section inequalities are exact; the printed decimal bounds have no full interval certificate.

We vary $(N_x,N_y,\theta)$ across $(128,192,0.5)$, $(192,240,0)$ and $(224,336,0.5)$, with section widths $12,24,48,64$ and quadrature orders 10 and 16. Each radius has a raw upper/lower pair, a within-mesh width spread, and an independent parent/mesh comparison. For the entropy-difference route the empirical allowance is $2\times10^{-13}$ plus three times the sum of the largest mesh and quadrature changes. The floor covers signed near-zero values of order $10^{-13}$ for large regular graph balls and is distinct from the width error. The direct CMI point estimate is flagged as resolved above three allowances. Values below that threshold retain their signs and an upper estimate. [Finite sections and raw signed data](data/cmi) · [Matched radius summary](data/cmi_summary.csv) · [Resolvent implementation](src/cmi_halfline.py)

## A positive calculation for smaller signals

At fine scales subtraction of two logarithms hides the regular tail. On a finite strip containing the entire ball let $E=R_W\setminus S$, $H=t(P_{R_W}+tI)^{-1}$, $M=H_{AA}$ and $Y=H_{EA}M^{-1/2}$, using a Cholesky whitening or a positive square root. Another Schur complement gives the integrand $-\log\det(I-T)$ with $T=Y^\dagger(H_{EE})^{-1}Y$. Both factors of $Y$ are small outside a distant graph ball. One check solves $H_{EE}X=Y$ approximately by conjugate gradients, bounding the missed energy using $H_{EE}\succeq t/(1+t)$. A tighter calculation minimizes a positive energy over an extension $Z$ of the columns of $Y$ into the ball. Write $V=(Y,Z)$ in exterior/interior order and $B=H^{-1}=I+P_{R_W}/t$. The minimum of $J=V^\dagger B V$ is exactly $T$. For any trial, with $g=(BV)_S$, one has

$$
 J-g^\dagger g\ \preceq T=J-g^\dagger B_{SS}^{-1}g\ \preceq J .
$$

We approximately solve $(P_S+tI)Z=-P_{SE}Y$ in the ball eigenbasis. A floor of $5\times10^{-14}$ stabilizes this **trial solve only**. The independent full-strip band SVD evaluates $J=V^\dagger V+(\sqrt P V)^\dagger(\sqrt P V)/t$ and its residual with the unmodified spectrum. At fixed $t$, this gives lower and upper bounds without differencing order-one entropies. An independent zero-trial bound controls poorly conditioned nodes. For the finite-section CMI, integrate with the low-$t$ floor $e^{-57}$, corresponding to a universal omitted allowance $4.08\times10^{-23}$. Validation against an exact small finite-strip CMI tests the normalizations. The resulting positive lower bound also bounds the half-plane CMI from below when the region grows past the finite strip, by the CMI chain rule. Its upper bound describes that finite strip. To upper-bound the half-plane would require adding the right/left width correction, whose numerical resolution can exceed these tiny values. [Positive completion](src/cmi_completion.py) · [Exterior Krylov check](src/cmi_positive.py)

## Measured radial profiles

| Graph radius | Regular $m=-1.5$, positive bracket | Exceptional $m=-1$, dual sections | Exceptional $m=-0.5$, dual sections |
|---:|---:|---:|---:|
| 16 | $3.215\times10^{-10}$ (direct) | $4.057\times10^{-8}$ | $9.812\times10^{-7}$ |
| 20 | $[3.6782,3.6786]\times10^{-12}$ | $9.565\times10^{-9}$ | $3.020\times10^{-7}$ |
| 24 | $[4.3678,4.3745]\times10^{-14}$ | $2.815\times10^{-9}$ | $1.360\times10^{-7}$ |
| 30 | $[5.9055,6.0372]\times10^{-17}$ | — | — |
| 32 | — | $3.754\times10^{-10}$ | $4.125\times10^{-8}$ |
| 36 | $[0.8275,1.4784]\times10^{-19}$ | — | — |
| 40 | — | $7.369\times10^{-11}$ | $1.658\times10^{-8}$ |

The direct $W=64$ half-plane bracket uses the finest mesh. At $\ell=40$ the estimated absolute allowances for the two exceptional masses are $2.89\times10^{-13}$ and $9.58\times10^{-11}$. The regular positive-completion entries use $W=40$, $(N_x,N_y,\theta)=(144,192,0.27)$ and order 8. At $\ell=30$ the order-4 coarse calculation gives $[5.9064,6.0338]\times10^{-17}$ and at 36 gives $[0.8276,1.4564]\times10^{-19}$. These are rounded estimates of variational brackets at the sampled quadratures. Reaching $10^{-19}$ requires the positive calculation. The direct entropy-difference calculation already loses this tail at radius 24. In an independent exterior Krylov calculation, nine iterations give regular CMI lower estimates of $5.25\times10^{-17}$ and $7.12\times10^{-20}$ at 30 and 36.

For a positive estimate of the residual width error, on a periodic transverse parent the upper construction is the core resolvent of the strip that remains after removing the $W-1$ left cells. The log-determinant spread between this enlarged domain and the right $W$-cell domain has the same positive exterior representation. Here the exterior consists of full transverse layers, so each tangential momentum can be solved separately. In each fiber we form the positive factor of $H_{EE}$ and whiten $H_{EA}$ with the singular values of that factor. The objective uses the momentum-averaged loss and an average core normalization. This avoids differencing the two nearly identical entropy increments. On the $96\times144$ parent of the coarse regular completion, the matched $W=40$ width correction is $1.720\times10^{-26}$ at both tested orders with a further universal $1.12\times10^{-25}$ low-$t$ upper allowance. At widths 40 and 48, changing parent size, twist and order still gives a correction below that allowance. The largest condition number of the factor at the tiny-$t$ end in the matched calculation is $4.7\times10^{13}$. The independently changed transverse sizes check this source of sensitivity. The matched coarse finite-domain upper value plus this correction bounds any intermediate-domain CMI in exact arithmetic on that parent. For the infinite parent the sections depend on the continuum Fourier coefficients. The mesh comparisons support the reported small width effect there. [Coarse positive calculation](data/cmi/completion_base_order4.csv) · [Refined positive calculation](data/cmi/completion_fine_order8.csv) · [Matched width correction](data/cmi/width_defect_matched.csv) · [Independent width corrections](data/cmi/width_defect_positive.csv)

The regular inverse slopes from the positive brackets are 0.9022–0.9026 for radii 20 to 24, 0.9080–0.9113 for 24 to 30, and 0.9101–1.0017 for 30 to 36. These effective lengths quantify a finite range of measured decay. They do not prove finite half-plane Markov length. For $m=-1$ the radial log-log slopes on $[16,24],[24,32],[32,40]$ are 6.58, 7.00 and 7.30. For $m=-0.5$ they are 4.87, 4.15 and 4.09. No asymptotic power is fitted. The prior independent exceptional-slice theorem already rules out a uniform exponential half-plane CMI bound at those two masses.

![Half-plane boundary-cell CMI and the width uncertainty](figures/cmi_halfline.png)

Open triangles in the first panel denote empirical upper estimates for unresolved direct subtractions. The open squares and whiskers are the positive regular brackets. Triangles along the dashed floor in the second panel denote width spreads below the direct numerical resolution.

## Reproduction

Run in the half-plane study directory with the repository's pinned Python dependencies. The raw files retain particle/hole quadrature sensitivity, signed values and section timings. The production script skips existing width tables. Supply a fresh output directory to rerun independently.

~~~sh
python scripts/run_cmi.py
python scripts/run_cmi_positive.py --mesh base --order 4 --steps 5
python scripts/run_cmi_positive.py --mesh fine --order 8 --steps 9
python scripts/run_cmi_completion.py --mesh base --order 4 --trace
python scripts/run_cmi_completion.py --mesh fine --order 8
python scripts/run_cmi_width_defect.py
python scripts/run_cmi_width_defect.py --matched
python scripts/summarize_cmi.py
python -m pytest -q tests/test_halfline_cmi.py
~~~

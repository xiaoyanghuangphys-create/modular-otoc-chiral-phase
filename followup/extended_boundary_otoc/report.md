# Can a growing boundary OTOC measure chiral central charge?

At fixed strip width, a growing interval can select a chiral mode if the probe filters the momenta of the modes it creates. We find a directional channel count in the original reduced state of a free Chern insulator. A smooth average of a local operator with nonzero stress-tensor overlap gives a different result. Two such operators with identical leading stress vertices give fourth cumulants differing by a factor of 9.46 at the largest length tested. A separate locality result holds for **every bounded end operator** at fixed modular time. It controls the comparison between modular flows even as the supports grow.

![Four panels showing the shift of the modular OTOC peak upon cooling, the approach of the stress calibration to the CFT value, the two-mode packet signal at a crossing and an avoided crossing, and the charge inferred for matched and unmatched stacks](extended_otoc.png)

The upper panels use the smoothly weighted kinetic densities. The time profiles are each divided by their own peak. The lower panels use the two-mode kinetic operator at physical modular temperature. Open circles on the lower-left curve use the finite rectangle's own modular Hamiltonian. In the lower-right panel R and L designate oppositely oriented free complex channels. [Figure code](analyze.py) · [Recorded predictions](predictions.md)

## Geometry and the quantity measured

Start with the filled lower band of the infinite-plane Qi–Wu–Zhang (QWZ) Chern insulator and retain a strip of $W$ rows. In its long direction take three consecutive intervals of lengths $\ell,k\ell,\ell$. The end centers are separated by $D=(k+1)\ell$. All $2W$ orbitals per column belong to the state. Both insertions act on the outer row of their respective ends. The principal test uses $W=2$, $m=-1$, $k=1$, where a left-row entanglement branch crosses zero with independently measured slope $v=1.999999993$. The unreflected parent has $c_-=+1$ in the repository orientation. We compute both the modular flow of the entire strip and the modular flow of its actual finite $ABC$ marginal. [Model and orientation](../growing_interval_cmi/theory.md) · [Spectral calibration](data/stress_projection.csv)

For centered Hermitian insertions, write $X_s=\rho^{-is}X\rho^{is}$ and use the same density matrix in the trace, except in the explicitly cooled control below. Define

$$
F=\operatorname{Tr}(\rho^{1/4}X_s\rho^{1/4}Y\rho^{1/4}X_s\rho^{1/4}Y),
\qquad Q_X=\operatorname{Tr}(\rho^{1/2}X\rho^{1/2}X).
$$

In this report $P$ denotes the sum of the two cross pairings divided by $Q_XQ_Y$, and $K_4$ denotes the fully connected fourth cumulant divided by $Q_XQ_Y$. Thus the normalized OTOC is $F/(Q_XQ_Y)=1+P+K_4$ and its excess over the separated baseline is $G=P+K_4$. A four-cycle Wick contraction computes $K_4$ directly, avoiding subtraction of order-one backgrounds. The arrival ray of the unreflected crossing is $s_\star=-D/v$ with these time and coordinate conventions. [Contour algorithm and Fock-space check](wick.md)

## 1. Theorem 3 extends to arbitrary growing end operators

Let $\eta=I(A:C\mid B)$ and let $E$ be the Hilbert–Schmidt norm of the difference between the $ABC$ and $AB$ evolutions of $X$, sandwiched between two $\rho_{ABC}^{1/4}$ weights. Theorem 3 of the supplied *modular_markov_note.pdf* bounds $E/\|X\|_\infty$ by a function $R_d(s,\eta)$ with $d=\min(\dim A,\dim C)$. We derive the bound

$$
\frac{E}{\|X\|_\infty}\ \le\ R_2\!\left(s,\min\{\eta,2\log 2\}\right).
$$

The dimension in this bound is always two. The proof lifts a contraction to a Hermitian operator after adjoining one independent qubit. A contraction is the average of two unitaries, whose Hermitian lifts are balanced reflections. Each reflection acts as a Pauli operator on a two-dimensional factor of the enlarged $A$. Moving its complementary factor into $B$ can only reduce the CMI by the chain rule. Applying the source theorem to the two reflections gives the result by linearity. [Precise statement, proof and treatment of singular states](theorem.md)

If $\eta_\ell\to0$, this controls every sequence of norm-one end probes at fixed $s$. For $\eta_\ell=O(\ell^{-p})$ any $p>0$ suffices, with a guaranteed growing window $|s|\le [p/(2\pi)-\epsilon]\log\ell$ for a positive time coefficient. For the entire fixed-width strip, a separate collar-CMI and static-correlation estimate gives vanishing **raw connected** OTOC at fixed $s$, uniformly for even Hermitian operator-norm contractions. That conclusion uses the complete exterior of the collar. The contiguous three-interval CMI directly bounds the finite-$ABC$ flow comparison. Converting either four-point estimate to fluctuation units incurs the factor $\|X\|_\infty^2\|Y\|_\infty^2/(Q_XQ_Y)$. [Full-strip argument and normalization](theorem.md)

In the finite rectangle at $s=1$, the first-neighbor probe gives $E/\|X\|_\infty=1.56\times10^{-8}$ at $\ell=64$ and $4.88\times10^{-12}$ at $\ell=256$. The respective qubit ceilings are $0.0313$ and $0.00224$. On the arrival ray $|s|\simeq\ell$, the bound reaches its trivial cap of two for these data. A finite arrival signal is therefore compatible with asymptotic Markovianity at fixed time. [Measured errors and CMI bounds](data/open_bounds.csv)

## 2. A stress-tensor prediction and its physical-state test

Li and Haldane related the low-lying entanglement spectrum to edge excitations. Li, Lin, Alavirad and McGreevy's operator hypothesis identifies the boundary part of the modular Hamiltonian of a smooth disk with a chiral CFT generator through a low-energy isometry. A fixed-width strip has two interfaces. Even in the presence of an isolated crossing, computing a thermal four-point trace of a specified microscopic operator requires determining its projection and the momenta that contribute to that trace. [Li and Haldane](https://arxiv.org/abs/0805.0332) · [Operator hypothesis, Sec. 2.2](https://arxiv.org/pdf/2510.23720v3)

For a single uniformly translating thermal chiral stress tensor, let $\lambda=\beta|v|$ be its thermal length and smear both ends with $f(u)=\sin^2(\pi u)$ on $0<u<1$. At alignment the prediction for $\ell/\lambda\to\infty$ is

$$
P\longrightarrow 2,\qquad
\frac{\ell}{\lambda}K_4\longrightarrow\frac{140}{\pi c_{\rm active}},
\qquad \frac{F}{Q_XQ_Y}\longrightarrow3 .
$$

The coefficient follows from the variance and fourth cumulant of the chiral thermal energy, multiplied by $\int f^4/(\int f^2)^2$. The active branch has positive Virasoro charge $c_{\rm active}$; propagation direction supplies its sign when combining right and left sectors. An independent integration of Virasoro Ward correlators at $c_{\rm active}=1$ gives $44.19771$ at $\ell/\lambda=4$ and tends to $140/\pi=44.56338$. The finite thermal interval with its own geometric modular flow gives $44.06338$ at ratio four and the same asymptote. [Derivation and both Ward benchmarks](cft.md)

We tested the first-neighbor kinetic density with form factor $\sin p$ and a second probe with $2\sin p-\tfrac12\sin(2p)$. Their outer-row matrix elements divided by the crossing energy both tend to $1/2$. The lattice test first fixes the speed from the spectrum, then evaluates both operators at the same predicted time. The last column below is the two-range probe. All entries are $\ell K_4/\lambda$ in the physical state, with $\lambda\simeq2$. [Projected vertices](data/stress_projection.csv) · [Whole-strip results](data/strip_long.csv) · [Finite-$ABC$ results](data/open_deep.csv)

| Modular generator | $\ell$ | First neighbor | Two ranges |
|---|---:|---:|---:|
| Entire strip | 128 | 0.01467 | 0.14949 |
| Entire strip | 256 | 0.01579 | 0.15099 |
| Entire strip | 384 | 0.01599 | 0.15127 |
| Finite $ABC$ | 256 | 0.01615 | 0.15147 |

At $\ell=128$ the largest sampled $G$ occurs at $s/s_\star=1.75$ and $1.875$ for the two physical probes. The time step in this scan is $0.125|s_\star|$. Spatial smearing narrows momentum transfer, while the common momentum of the two fermion legs still ranges across the thermally occupied band. Even an exactly translating free chiral CFT exhibits this ambiguity. Adding a third-derivative bilinear preserves the microscopic probe's zero and slope at the crossing and changes the inferred charge at fixed temperature in the $\ell\to\infty$ limit. This supplies an analytic counterexample independently of the accessible lattice lengths. [Time scans](data/strip_sweep.csv) · [Continuum counterexamples](cft.md)

**Cooling tests the low-energy interpretation.** In the full strip we replaced the state in the thermal contour by $\rho_r=\rho^r/\operatorname{Tr}\rho^r$, retaining the original generator for $s$ and setting $\lambda=r|v|$. Holding $\ell/\lambda=4$, the two scaled lattice cumulants move from $4.230$ and $3.449$ at $r=4$ to $44.243$ and $44.360$ at $r=64,\ell=512$. Relative to the finite-length CFT prediction these correspond to $c_{\rm active}=0.9990$ and $0.9964$. At $r=32$ both sampled time profiles peak at the predicted arrival. This recovery requires suppressing thermally populated higher energies in the state. The unmodified marginal is the $r=1$ test above. [Cooling calibration and apparent charges](data/cooling_calibration.csv) · [Mesh comparisons](data/strip_convergence.csv)

## 3. A calibrated directional probe in the original state

A second probe filters **each fermion momentum** on scale $1/\ell$. Choose two orthonormal wave packets supported entirely in the end interval, with envelopes $\sin^2(\pi u)$ and $\sin(2\pi u)$ on the selected edge spinor. Compress the one-particle $\sin p$ operator to this pair and divide by its positive eigenvalue, which scales as $1/\ell$. Its eigenvalues are then $\pm1$. Second quantize, center and put the translated copy in $C$. On the calibrated ray the two modes become independently half occupied and translate onto the target. The resulting variable $n_1-n_2$ has variance $1/2$ and fourth cumulant $-1/4$. We predicted **$K_4\to-1$, $P\to2$, $G\to1$** on arrival, with $K_4,P\to0$ on the reverse ray. [Construction and calibration](packets.md)

| Generator and length | $Q_X$ | Arrival $K_4$ | Arrival $P$ |
|---|---:|---:|---:|
| Entire strip, $\ell=32$ | 0.488206 | −0.976509 | 1.883289 |
| Entire strip, $\ell=512$ | 0.499950 | −0.999900 | 1.999785 |
| Entire strip, $\ell=2048$ | 0.499997 | −0.999994 | 1.999987 |
| Finite $ABC$, $\ell=256$ | 0.499801 | −0.999599 | 1.999141 |

In the finite rectangle the reverse-ray $|G|$ is below $6\times10^{-15}$ at $\ell=256$. In the entire strip, reflection exchanges the two directions, and $k=1,2,4$ all give the same arrival cumulant to six decimal places at $\ell=2048$. At the largest length a second grid with 65,536 longitudinal momenta changes $K_4$ by at most $4.5\times10^{-16}$ over the 45 matched cases. [Full-strip packets](data/packet_fine.csv) · [Finite-rectangle packets](data/open_packet.csv) · [Grid checks](data/packet_grid_check.csv)

For $N=N_++N_-$ independent free complex branches sampled with equal weight and a common speed magnitude, denote the normalized fourth cumulants on the two rays by $D_\pm$. Additivity gives $D_\pm=-N_\pm/N^2$. The corresponding signed estimate is $(D_--D_+)/(D_++D_-)^2$. In the lattice stacks at $\ell=512$ it returns $+1.00010,-1.00010,+2.00020,0,+1.00010$ for R, L, 2R, R+L and 2R+L. Two right movers coupled with weights $(1,1/2)$ instead give $1.47074$ at true charge two. A probe blind to the left mover of an R+L pair gives $+1.00010$ at true charge zero. [Direct-sum Wick measurements](data/packet_stacks.csv)

There is a further limitation intrinsic to **fixed width**. At $m=-1.5$ the bulk has the same Chern number as at $m=-1$, but the two interfaces hybridize at $W=2$, leaving minimum $|h|\simeq0.1972$. On the prescribed ray the packet cumulant falls from $-0.695$ at $\ell=32$ to $-3.4\times10^{-6}$ at 512 and $-1.9\times10^{-10}$ at 2048. The strictly one-dimensional infrared limit of this strip can lose the crossing altogether. [Gap as a function of width](data/strip_gaps.csv) · [Same-phase and trivial controls](packets.md)

The RG interpretation thus has a concrete realization in the original state: projecting both momenta resolves a specified chiral crossing on times proportional to $\ell$. The resulting free-branch count measures $c_R-c_L$ when the participating branches, speeds and couplings are calibrated. For a general interacting edge, a central-charge readout would require showing that the projected probe is the physical stress tensor in every thermally contributing sector, or deriving a different universal calibration. The operator Li–Haldane hypothesis alone leaves these probe matrix elements undetermined.

## Reproduction

The finite-$ABC$ and full-strip implementations use independent representations of the reduced covariance. The four-point evaluator has a direct many-body Fock-space regression. The CFT reference is computed independently of both lattice methods. Use the repository's pinned Python dependencies. [Full-strip algorithm and run commands](strip.md) · [Finite-rectangle algorithm and run commands](wick.md) · [Continuum calculation](cft.md) · [Packet algorithm and run commands](packets.md) · [Theorem checks](theorem_checks.py) · [All measurements](data)

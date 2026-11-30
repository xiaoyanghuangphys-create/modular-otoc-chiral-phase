# Modular OTOCs and conditional mutual information on a half-plane

This study compares three noiseless Chern insulators at a single entanglement cut. At the regular mass $m=-1.5$, an independently reproduced connected signal survives on the directed $v=-5$ ray at time 1024. At the two exceptional masses the corresponding measurements resolve much stronger signals in both directions out to $|v|=16$ and beyond. The analytic limiting cone speed and the regular half-plane Markov length remain open.

**[Report](report.md) · [Report with technical appendices (PDF)](report.pdf) · [Data index and hashes](data/manifest.json) · [Figures](figures)**

## Algorithms

| Calculation | Method and implementation | Results |
|---|---|---|
| Direct half-plane OTOC | [Fold the cross-cut projector into one Hermitian Hankel matrix](hankel.md) · [source](src/hankel.py) | [Uniform transforms](data/hankel), [late rays](data/late), [contact-clustered quadrature](data/warped), [complex kernel checks](data/ray_checks.csv) |
| Independent half-plane solver | [Commuting boost, positive overlaps, multiprecision bands and stationary phase](direct.md) · [scripts](scripts/run_direct.py) | [Direct comparison](data/direct_comparison.csv), [regular late rays](data/direct_regular_late.csv), [real-saddle terms](data/direct_regular_saddles_L1.csv), [branch velocity scans](data/direct_regular_branches.csv) |
| Increasing physical widths | [Positive covariance factors and width/mesh controls](width.md) · [source](src/strip_rays.py) | [Signed kernels](data/width_rays.csv.gz), [resolution table](data/width_convergence.csv), [late regular fit comparison](data/width_regular_late_fits.csv) |
| Entire-exterior CMI | [Dual boundary resolvents, positive exterior and completion calculations](cmi.md) · [source](src/cmi_halfline.py) | [Radial profiles and finite-size allowances](data/cmi_summary.csv), [positive regular brackets](data/cmi/completion_fine_order8.csv), [raw inputs and diagnostics](data/cmi) |

The local operators are translated orbital-1 parities on the first cell of $x\ge0$. Each ray row records the signed integer $y$, modular time $s$, both doubled quarter kernels $X,Z$, and the connected polynomial or its constituent terms. Direct boost rows also include the unweighted propagator. The stored $\Delta F$ subtracts $G(0,y)$ at the same signed site. Data tagged “resolved” apply to the named estimator and numerical allowance. The signed raw value is retained when a point is censored.

For the main comparison, the finest available contact-clustered transform supplies exceptional points when available. Other points use the finest eligible uniform transform. The empirical point allowance takes three times the maximum complex-kernel change versus available peer methods, adds the normal-truncation and spectral-cutoff changes where measured, and propagates those changes through the exact polynomial. The signed scalar change is also checked. A point requires a peer comparison and a magnitude above three allowances. Boost points have their own refinement and spectral masks. The RMS tube flag specifically measures change between two full tube grids, so its allowance has a narrower scope than the signed-point allowance. Alternative time-window fits and held-out errors are saved in the [ray fit table](data/ray_fits.csv). [Comparison code](scripts/compare_rays.py)

## Reproduction

Commands start in this study directory inside the full repository. The published parent revision is 0f295a77228e8db42c9365f54478580ac6c95245. The earlier boundary-Markov study supplies its local ball and resolvent implementation. The pinned scientific stack supports Python 3.9–3.12.

~~~sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py verify
python scripts/reproduce.py commands
~~~

Verification checks the archived SHA-256 hashes and runs the repository tests. The release passed **46 tests**, including 16 tests for the half-plane study. This short replay computes three signed points from source at a fresh transverse length, Hankel cutoff, twist and circumference. In the recorded environment it took 43 seconds and peaked at 152 MB. The relative changes were $2.5\times10^{-10}$ at $m=-1.5$, 0.61% at $m=-1$ and 0.52% at $m=-0.5$. The production refinements and independent boost calculations supply the stronger checks quoted in the report. [Archived replay](data/replay.json)

~~~sh
python scripts/replay.py --out /tmp/half-plane-replay.json
~~~

For all raw curves, empirical masks, CMI brackets, figures and the paginated report, run the following. The destination must be a new directory outside the checkout. The driver copies the relevant repository, starts the study's data and figure folders empty, and keeps intermediate width checkpoints in separate temporary directories. The numerical generators expose their exact parameters in their source and output tables. Reproductions can differ in runtime metadata and floating-point low bits.

~~~sh
python -m pip install -r ../../requirements-report.txt
python scripts/reproduce.py full --destination /tmp/half-plane-otoc-full --pdf
~~~

The report can also be rebuilt from the archived data and figures with the following command.

~~~sh
python scripts/build_report.py
~~~

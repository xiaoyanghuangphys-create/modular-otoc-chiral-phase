# Noiseless boundary Markov length

A follow-up to *Modular dynamics at a Chern-insulator entanglement cut*. The study compares the whole exterior of a microscopic boundary core across pure QWZ representatives, using the same parent and buffer geometry.

**Read the [report](report.md) or [PDF](report.pdf).** At fixed width, every isotropic mass between −2 and −1 has exponentially decaying CMI with a uniform tangential length. At −1 and −0.5, a locally visible deterministic slice excludes every exponential for a one-site core in the half-plane and on infinite strips of width at least two. At −1.5 the half-plane question is open. The measured profile drops below the signed estimator’s resolution at radius 20. A second estimator bounds its finite-grid value below roughly 7.7 × 10⁻¹³ at radius 40, where the exceptional models give 7.35 × 10⁻¹¹ and 1.65 × 10⁻⁸ nats.

## Algorithms and results

The [algorithm and pseudocode](algorithm.md) describe the full calculation and its validation.

| Measurement | Algorithm | Results |
|---|---|---|
| Endpoint classification, momentum spectra and core weights | [Analytic proof and atlas](sections/spectral.md), [occupied and empty spinor SVD](src/strip_spectrum.py) | [Margins](data/spectral_margins.csv), [refinement](data/spectral_refinement.csv), [85-digit checks](data/spectral_precision.csv), [core weights](data/spectral_core_cdf.csv), [raw atlas](data/spectral_atlas.npz) |
| Boundary CMI, both signed entropy increments | [Matrix-valued core resolvent](src/cmi_resolvent.py), [geometry and checkpoints](scripts/run_cmi.py), [Fourier bounds](scripts/cmi_brackets.py) | [Matched resolution table](data/cmi_resolution.csv), [raw scans](data/cmi_runs), [independent enclosures](data/cmi_bracket_checks.csv), [log-time quantiles](data/cmi_t_quantiles_fine.csv) |
| CMI tails and numerical precision | [Fit windows, censoring and held-out prediction](scripts/analyze_cmi.py) | [Local slopes](data/cmi_local_slopes.csv), [fit diagnostics](data/cmi_fit_windows.csv), [sampled envelopes including upper estimates](data/cmi_grid_envelopes_with_limits.csv), [interlacing](data/cmi_interlacing.csv) |
| Analytic half-plane obstruction | [Resolvent inequality and nonanalyticity proof](report.md#an-obstruction-from-a-local-function-of-the-covariance), [independent finite-torus check](scripts/check_endpoint_obstruction.py) | [Signed filter checks](data/obstruction_checks.csv), [two-cell endpoint dispersion](data/obstruction_slices.csv) |
| Ordinary MI, interior cores and disks | [Whole-exterior Krylov MI and analytic brackets](src/exterior_information.py), [control driver](scripts/run_controls.py) | [Bulk and strip MI](data/matched_mi.csv), [core sizes and depths](data/geometry_controls.csv), [disk boundary](data/disk_buffer.csv) |
| Chirality and local modular flow | [Disk and regulated contour algorithms](scripts/dynamics_candidate.py), [independent phase resolution](scripts/check_candidate_phase.py) | [Disk commutator](data/dynamics_disk.csv), [raw maps](data/dynamics_arrays), [ridges and threshold crossings](data/dynamics_fronts.csv), [weighted error](data/dynamics_truncation.csv) |

See the [model table](data/models.csv), [plot collection](figures), [file hashes and resource use](data/manifest.json) and [clean benchmark replay](data/reproduction_check.json). Supporting sections are source fragments for the assembled report. Its internal links and figures resolve from this directory.

## Reproduce

From the repository root with Python 3.9–3.12, run the following commands. The full precision suite uses mpmath. The data analysis and plotting use pandas and Matplotlib.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r followup/noiseless_boundary_markov/requirements.txt
cd followup/noiseless_boundary_markov
python scripts/reproduce.py verify
```

The verification runs both test suites and reconstructs eight production comparisons from source, including the radius-40 exceptional CMI. A same-environment run agreed to the last stored digit. Tolerances in the script allow small linear-algebra differences. To regenerate the figures and analyses from the archived measurements, run `python scripts/reproduce.py figures`.

To run every production grid from scratch, select a new directory outside the checkout. The driver creates it, copies the required source, recomputes from empty data directories, then compares selected outputs with this checkout. The radius-64 dense symmetric eigensolves need several GB of RAM. The archived data allow all analyses without running these large jobs.

```sh
python scripts/reproduce.py full --destination /tmp/noiseless-markov-reproduction
```

Individual stages are restartable for the large CMI grids. For example, `python scripts/run_cmi.py --stage main --save-marginals` computes missing signed checkpoint rows in the current results directory. `python scripts/cmi_brackets.py` and `python scripts/check_cmi_brackets.py` evaluate independent lower and upper inequalities. All raw radii and fit cutoffs are in the scripts and data. No random seed is needed for the production runs. The one randomized regression test sets its own seed.

To rebuild the report after editing the source sections, use the following commands in this directory.

```sh
python -m pip install -r ../../requirements-report.txt
python scripts/build_report.py
```

The unpublished modular-Markov note is cited and fingerprinted in the original [source audit](../../report/sources.md). All computations run without the note.

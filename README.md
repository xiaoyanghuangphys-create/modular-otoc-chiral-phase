# Chiral modular flow and boundary Markov length

This repository contains a series of reproducible studies of free-fermion Chern-insulator ground states.

## Growing boundary probes and chiral central charge

A dimension-independent extension of Theorem 3 controls the modular flow of arbitrary bounded end probes at fixed time. On times proportional to the interval length, a two-mode wave packet counts matched free chiral channels in the physical strip state. Two local kinetic densities with identical leading stress overlap give different fourth cumulants. Cooling the strip recovers the calibrated stress-tensor result, and hidden or hybridized channels explain the limits of the charge readout.

[Report and figure](followup/extended_boundary_otoc/report.md) · [Theorem and proof](followup/extended_boundary_otoc/theorem.md) · [Continuum calculation](followup/extended_boundary_otoc/cft.md) · [Algorithms and reproduction](followup/extended_boundary_otoc/strip.md) · [Measurements](followup/extended_boundary_otoc/data)

## Half-plane limit of growing-interval CMI

At fixed interval lengths, extending the three rectangles into the bulk gives a strictly positive CMI per additional transverse row. The total grows linearly with depth, even where moderate widths appear to give a plateau. The per-row density decays with buffer length. The study compares finite rectangles against a separate transverse-momentum calculation and measures the signed boundary excess after subtracting the bulk.

[Report and figure](followup/width_first_cmi/report.md) · [Order-of-limits derivation](followup/width_first_cmi/theory.md) · [Measurements](followup/width_first_cmi/data)

## Growing-interval boundary CMI

For a fixed-width marginal of the infinite-plane Chern insulator, the conditional mutual information of intervals of lengths ℓ, kℓ and ℓ vanishes as ℓ grows. The rates vary within the same Chern phase. This study compares single-row and wider strips, checks Chen and Grover’s continuum criterion, and tests the finite-aspect-ratio dependence.

[Report and figure](followup/growing_interval_cmi/report.md) · [Fixed-width proof](followup/growing_interval_cmi/theory.md) · [Numerical data](followup/growing_interval_cmi/data)

## Half-plane boundary dynamics

Direct single-cut calculations measure the connected quarter-regulated modular OTOC and the same boundary cell’s conditional mutual information. The half-plane data resolve a weak directed signal beyond the fastest band of a two-cell strip, as well as much larger fast-ray signals at the two exceptional masses.

[Research report](followup/half_plane_otoc/report.md) · [PDF](followup/half_plane_otoc/report.pdf) · [Algorithms and reproduction](followup/half_plane_otoc/README.md) · [Signed results and numerical checks](followup/half_plane_otoc/data)

## Noiseless boundary Markov length

The follow-up proves finite Markov length for generic chiral representatives at fixed strip width. At two exceptional masses a one-site boundary core rules out every exponential CMI bound directly in the infinite half-plane. The generic half-plane case remains open. Matched finite-volume results, spectral proofs, error diagnostics, disk chirality and regulated modular propagation accompany the report.

**[Research report](followup/noiseless_boundary_markov/report.md) · [PDF](followup/noiseless_boundary_markov/report.pdf) · [Algorithm](followup/noiseless_boundary_markov/algorithm.md) · [Reproduction](followup/noiseless_boundary_markov/README.md) · [Data](followup/noiseless_boundary_markov/data) · [Figures](followup/noiseless_boundary_markov/figures)**

## Earlier study of modular dynamics

A reproducible Gaussian-fermion study of entanglement-cut locality, directed regulated propagation, and the ordinary circuit depth of finite modular unitaries.

**Read the [main report](report/report.md), [PDF edition](report/report.pdf), or [one-page findings](report/summary.md).** All 14 quick tests pass. A fresh full run reproduced all 106 NPZ files array-for-array. [Clean-run comparison](report/reproduction_check.json). The [parameter table](data/parameter_summary.csv) records results and unresolved quantities for all 18 parent/noise settings. The [map atlas](figures/parameter_atlas.pdf) compares both insertion conventions. The parent workspace’s earlier modular-flow project is a separate checkout.

## Run locally

The archived calculations used CPython 3.9.6, NumPy 2.0.2, SciPy 1.13.1 and Matplotlib 3.9.4. Python 3.9–3.12 is suitable for the pinned scientific dependencies. From this repository:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
python scripts/reproduce.py --analysis-only
```

Use `python scripts/reproduce.py --full` to regenerate all raw data and repeat the analysis. The full run performs dense diagonalization and quadrature for the largest strip masks. The long-circumference dynamics instead use independent $k_y$ blocks. The runner limits BLAS threads. It replaces generated tables and figures in this checkout; a fresh clone permits an independent reproduction and comparison. For the PDF add `python -m pip install -r requirements-report.txt` then `python scripts/render_report.py`. You can also pass `--pdf` to the reproduction driver. For individual scripts that import the package, set `PYTHONPATH=src`.

## Files and conventions

- [Source and assumptions audit](report/sources.md). The repository contains generated results and citations. To consult the supplied note, supply your local `modular_markov_note.pdf` and the Lim–Kim v2 paper, sometimes named `2508.16826v2 (2).pdf`, under the ignored `local_sources/` directory. These materials are optional for running the numerical scripts. The note’s hash is in the audit.
- [Numerical model and kernels](src/chiral_modular) implement the lower-band projector, Chern sign, actual marginal modular flow, cyclic Gaussian determinants, CMI and target-specific static witness.
- [Run and plot scripts](scripts), [finite-grid parameters](configs/disk.json), [test suite](tests) and [validation report](report/validation.md).
- [Data index, code hashes and commands](data/manifest.json), [dynamical map manifest](data/dynamics_manifest.csv), [uniform static corrections](data/dynamics_purification.csv), [finite-depth exclusions](data/dynamics_depth.csv), [independent SVD benchmark](data/depth_svd.csv), and [direct cone comparisons](data/optimized_cones.csv).
- [Raw static profiles](data/static_profiles.csv) measure the entire exterior. The [wide-strip CMI](data/static_tail_wide.csv) uses a local resolvent; the [same-geometry interlacing result](data/static_interlacing.csv) provides an independent evaluation. Tables retain negative roundoff values.
- Figures are available in PNG with companion PDF or SVG. Stored `.npz` maps use signed tangential coordinates and contain $F(s,y)$, the one-probe $Q$, time and coordinate axes. Recover $F_d=Q^2$, $G=F-F_d$ and temporal changes from these arrays. Missing threshold crossings in the CSVs are blank.

All postprocessing is local. The exact support convention and operator-norm error model are explained in the report. The follow-up above addresses the original boundary CMI question. A thermodynamic fixed-threshold butterfly velocity remains open.

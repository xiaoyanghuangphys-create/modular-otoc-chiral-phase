## Reproduction and open questions

The local repository contains the complete single-particle algorithms, fast Fock-space tests, raw arrays, finite-grid summaries, reproducible region definitions, and plotting scripts. From its root use the following commands in a Python environment with the dependencies installed.

```sh
python3 -m pip install -r requirements.txt
python3 -m pytest -q
python3 scripts/reproduce.py --analysis-only
python3 scripts/reproduce.py --full
```

The analysis-only command consumes the saved arrays. The full command recomputes the ground-state benchmarks, tail integrals, dynamics, noise controls, circuit witnesses and report tables. For the optional PDF step, install the versions in `requirements-report.txt` and run `python3 scripts/render_report.py`. The PDF uses the same canonical Markdown and local figures. The source audit records how to identify the supplied note; neither its PDF nor the downloaded papers are distributed. The [data manifest](../data/manifest.json) and [map index](../data/dynamics_manifest.csv) identify the source revision or file hashes, size grids, precision settings, and normalization conventions.

Three questions remain. First, does the noiseless half-plane one-site CMI ultimately decay exponentially, as a power, or on an intermediate scale? The observed curvature and the dependence on mass and anisotropy allow several answers. Second, can stationary-phase analysis of the exact regulated contour explain both the observed ridge velocity and its falling peak height? A uniform long-time estimate would decide the fate of arbitrarily small fixed thresholds. Third, how much of the finite-instance lower bound survives interactions? The rank-one Gaussian purification construction uses the structure of these states. Extending the entropic bounds with smaller constants or improving the general static correction would permit tests without an efficiently computable Gaussian covariance.

The study did not simulate an interacting model, a quantum block-encoding circuit, a second lattice Hamiltonian family, or the complete collection of approximate-A1 partitions in Yang's theorem. No continuum or thermodynamic extrapolation of a mixed-state topological invariant was performed. The long-time velocity fits used fixed thresholds of at least 0.005. The $L_y=8192$ extension covers selected times and one primary probe; the other phases, deformation and noise grid have shorter time windows. The largest CMI geometry was reserved for the baseline. Exact row-by-row parameter coverage is in the manifests.

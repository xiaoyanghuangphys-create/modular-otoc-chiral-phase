## Algorithms and reproducibility

The numerical inputs are the Bloch Hamiltonian, region masks and integration parameters. All production profiles use the filled-band projector with zero added noise. The saved signed diagnostics allow independent choices of censoring threshold and fitting window. [Algorithm guide and commands](README.md) · [Source](src) · [Executable scripts](scripts) · [Data index and hashes](data/manifest.json)

**1. Build the covariance and measure endpoint weight.** Diagonalize the two-band symbol on the parent mesh. Use the occupied-link plaquette phase for the Chern number. Fourier transform the projector to obtain the common kernel. At fixed tangential momentum restrict the occupied spinor Fourier matrix to the transverse cells. Square the singular values to obtain occupation probabilities. Repeat with the empty spinor for hole probabilities. Sum squared left singular vector components at the core. Save momentum, probabilities, orbital weights and the exact-slice flag. Refine the momentum minimization and compare selected points against 85-digit arithmetic.

**2. Compute one-site CMI.** For each sign and retained width obtain the full-strip two-orbital spectral measure from its momentum fibers. For each radius diagonalize the actual restricted half-diamond covariance. Accumulate the core matrices of the resolvent. Integrate their signed log-determinant differences in panels in log time, then use inverse time and a common-moment cancellation for the infinite upper tail. Save particle and hole contributions, both conditional entropy increments and negative area. Vary order, both parent periods, widths and twists. Separately compute finite-mesh upper and lower bounds from Fourier-transformed full-strip Green columns using occupied and empty spinor SVDs. Check selected cases by eigenvalue interlacing and direct entropies on smaller, multi-site partitions.

**3. Distinguish models and geometries.** Hold parent, buffer and width fixed across masses. Apply numerical and size allowances before taking logarithms. Fit exponential, power, exponential times power and stretched exponential on alternative windows, and predict held-out radii. Record fixed-prefactor grid envelopes. Compute whole-exterior MI using cross-covariance norms and an independent Krylov reduction. Construct pure-parent and disk controls. Store the constituent entropies for dense runs.

**4. Measure chirality and modular response.** Use the lower-band projector on the oriented three-sector disk for the one-particle commutator and a central difference of the flowed entropy. On a separate cylinder form the actual marginal modular phases in each momentum fiber. Evaluate the parity contours by low-rank determinants and a Fourier transform across all targets. Locate the two half-axis maxima and the farthest crossing of each absolute threshold. Store missing crossings as empty fields. Repeat with reflection, the opposite cut, rotated probes, independent particle/hole phases and multiple widths and circumferences.

### Whole-exterior boundary scan

```text
for each parent mass, deformation, period and twist:
    build the lower-band projector P(kx,ky) and its real-space kernel
    for each width W:
        for each ky:
            restrict the parent projector to the W transverse cells
            store its spectrum and two-orbital edge-core weights
        average the full-strip core spectral measures over ky
        for each prescribed graph radius ell:
            X = all retained sites within ell of the core A
            form the actual marginal C_X from the parent kernel
            diagonalize C_X and retain the spectral measure at A
            for H in (particles, holes):
                for each quadrature node t:
                    M_R = sum of full-strip core weights / (t + occupation_H)
                    M_X = sum of buffered core weights / (t + occupation_H)
                    D_H = logdet(M_R) - logdet(M_X)
                integrate signed D_H over small-t panels and the inverse-t tail
            store both sign integrals, their sum, increments and error indicators
            cross-check deep results from the exterior norm of full-strip Green columns
```

Compare identical periods, widths, radii and cores across masses. Compare nested widths on each parent, then vary the parent mesh. Apply resolution flags before estimating slopes, envelopes and held-out errors. The full-strip measure retains every exterior site through tangential translation symmetry. The half-diamond is an actual marginal of the same state. A width with the same local mask can reuse its diagonalization. Compact projected measures are sufficient for the integration and heavy dense eigenvector arrays can be discarded.

| Check | Outcome |
|---|---|
| Baseline and follow-up quick tests | 30 passed, including direct entropy, compact modes, covariance margins, interlacing/resolvent identities, geometry and fermion-contour checks. |
| Source-only recomputation | Eight benchmark comparisons agreed exactly at stored precision in the same environment, including four masses for CMI, matched MI, radius-12 disk commutator and two time slices at all 256 OTOC targets. |
| Past radius-40 discrepancy | The old $96\times144$, $W=44$ result is reproduced at about $7.36\times10^{-11}$ by local resolvent and $7.37\times10^{-11}$ by interlacing. Last digits vary with endpoint treatment. |
| Data processing and purity | Independent dense tripartition tests pass. The complete-buffer reduced-minus-parent CMI stays negative on the production grid. |
| Precision and volume | Separate SVDs, selected 85-digit solves, panel changes, independent parent directions, nested widths, twists and signed tails are archived. Numerical enclosures evaluate analytic inequalities with empirical stability checks. |

The production sweep completed 1,394 of 1,394 planned CMI rows. Of 90 wide-strip points, 71 resolved points had independent mesh checks and 19 were censored. The analysis records 448 fits, 253 slope intervals, 180 primary SVD enclosures and 70 independent driver or mesh refinements. [Sweep validation](data/cmi_validation.json)

The clean partial reproduction copied source into a temporary tree without follow-up datasets. Archived results entered only the final comparison. The analysis and figure driver also completed in the publication checkout. The source-only benchmark replay took about 24 seconds on arm64, CPython 3.9.6, NumPy 2.0.2 and SciPy 1.13.1. Dense local diagonalization dominates the longest runs. A radius-64 half-diamond has 4225 sites and 8450 orbitals. Raw momentum maps and compact spectral measures are archived. Dense eigenvector work arrays can be regenerated. The manifest records measured checkpoint time, largest row time, file sizes and SHA-256 hashes. Row timings reuse some earlier diagonalizations. The optional regulator and Yang's auxiliary-partition scan were omitted to prioritize the noiseless matched profiles. [Recomputation record](data/reproduction_check.json) · [Interlacing checks](data/cmi_interlacing.csv) · [Spectral precision](data/spectral_precision.csv) · [Numerical inventory](data)

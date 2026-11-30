# Whole-strip algorithms and reproduction

The state in the physical scan is the restriction of the filled lower band of the infinite-plane Qi–Wu–Zhang model to $W$ rows. Translation in the long direction is retained in the modular generator. The finite-$ABC$ implementation instead computes a new modular Hamiltonian from the covariance restricted to $(k+2)\ell$ columns. [Physical observables and results](report.md) · [Finite-rectangle method](wick.md)

## Spectrum, probes and time units

1. At longitudinal momentum $p=2\pi(j+\theta)/N_y$, integrate occupied spinor outer products on the transverse $N_x$ grid. Their restrictions to the $W$ rows form columns of a matrix $L$ with $C(p)=LL^\dagger$. The existing real-gauge implementation pairs $\pm k_x$ columns. An SVD gives the eigenvectors and square roots of the occupations. For the low-occupation half, compute the entanglement energies as $h=\log(1-\sigma^2)-2\log\sigma$. Transverse reflection and an orbital transformation give the complementary states with energies $-h$. This retains their small hole probabilities. At each momentum the code checks both outer-row completeness and reproduction of the direct covariance from the spectral sum. Twisted grids avoid isolated singular occupation endpoints. [Occupied-spinor factor](../half_plane_otoc/src/strip_rays.py) · [Outer-row eigensystem](strip.py)
2. Calibrate $v$ at $m=-1$ before calculating the four-point function. Among the two eigenstates with smallest $|h(p)|$ choose the one with larger weight on the probed row. Use centered differences at $p=\pm10^{-4}$, then double the offset as a check. At $W=2$ the velocities are $1.999999993$ and $1.999999973$. In the opposite orientation reverse $p$. The gapped and trivial controls use the reference clock of the crossing model. A separate spectrum scan tabulates gaps and the projected kinetic form factors. [Calibration code](spectral.py) · [Gap measurements](data/strip_gaps.csv)
3. Place one copy of each kinetic probe on the first $\ell$ sites and one on the strip segment starting at $D=(k+1)\ell$. Multiply each bond hopping by $\sin^2(\pi u)$ at its midpoint and retain it only if both sites belong to the same end. The first-neighbor and two-range hopping coefficients are $(1)$ and $(2,-1/2)$ in the sine basis. Center each Hermitian bilinear by its expectation in the chosen ensemble. Its operator norm follows from filling all positive or all negative one-body eigenvalues and subtracting the mean. The two-mode packet uses its own compression and spectral normalization. [Hopping and Wick contractions](wick.py) · [Two-mode method](packets.md)
4. For ensemble power $r$ use $n_r=[1+\exp(rh)]^{-1}$, evaluated in logs. The physical state has $r=1$. For the OTOC at time $s$ each contour line has weights $n_r^{d/4}(1-n_r)^{1-d/4}$, $d=1,2,3$. Project these weights onto the two outer-row orbitals. For an $A$-to-$C$ line multiply by $\exp(-ish)$, then Fourier transform to the required site separations. The inverse FFT includes the twist correction. For an equal-end line use $d=2$ without a time phase. The autocorrelations, crossed pairings and six oriented four-cycles are then traces over the $2\ell$-dimensional one-body supports. The cross pairs and cumulant are evaluated before adding the separated autocorrelation product. [Fourier and contour code](strip.py) · [Independent direct plane-wave test](../../tests/test_extended_strip.py)

The generator for $s$ in the cooling scans is always the original $K=-\log\rho$. Equivalently, use time $s/r$ for the cooled state's own modular generator. The alignment time on a given branch is $-D/v$ and the thermal length in the stress comparison is $r|v|$. In the local-density tables, the label “aligned” follows the calibrated slope for each orientation, so compare the actual signed $s$ when studying reflection. The packet tables retain one unreflected clock for both signs. The quantity called “scaled_cumulant” in the strip files is $\ell K_4/(r|v|)$ with $K_4$ already in fluctuation units. “G_opnorm” is the raw connected OTOC divided by the fourth power of the probe operator norm.

## Grid checks

The 14 whole-strip density runs contain 634 rows including their repeated meshes, two hopping forms, powers through 64, reflection, $k=1,2,4$, mass and width controls and the 41-point signed time scans. The longest density probes have $\ell=384$ in the physical state and $\ell=512$ in the cooled state. Comparing meshes with different $N_x,N_y,\theta$ gives a maximum absolute change of $1.89\times10^{-8}$ in the scaled cumulant and $9.63\times10^{-10}$ in the normalized connected OTOC over the reported matched checks. For the two $\ell=512$ cooling comparisons the respective maxima are $2.63\times10^{-10}$ and $1.66\times10^{-11}$. These are changes under refinement. Finite-$\ell$ discrepancies from a continuum limit are larger. [Paired mesh differences](data/strip_convergence.csv) · [41-time sweep](data/strip_sweep.csv)

## Reproduction

With the repository dependencies installed, run the following from the repository root for the recorded whole-strip density and spectral scans. The script enumerates the archived masses, widths, powers, aspect ratios, twists, mesh sizes and output filenames. Its final analysis uses the committed CFT and packet reference tables. [Executable reproduction script](reproduce_strip.sh)

~~~sh
followup/extended_boundary_otoc/reproduce_strip.sh
~~~

To regenerate the independent continuum, packet, theorem and summary outputs, run these commands from the study directory. The finite-rectangle runs have a separate command list. The full repository test suite runs from the root with the source tree on the Python path. [Finite-$ABC$ reproduction commands](wick.md) · [Source dependencies](../../requirements.txt)

~~~sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 cft_reference.py
python3 packets.py
python3 theorem_checks.py
python3 analyze.py
~~~

~~~sh
# From the repository root
PYTHONPATH=src python3 -m pytest -q
~~~

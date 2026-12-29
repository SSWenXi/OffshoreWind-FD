# Numerical reproduction guide

Run from the repository root with Python 3.12. The tests used NumPy 2.0.2, SciPy 1.13.1 and Matplotlib 3.9.4. The scripts read local numeric arrays and CSV files. They neither import PyWind nor require a network connection after dependency installation.

```sh
python -m pip install -r method/requirements.txt
python method/run.py --case22
# For all benchmarks, statistical checks and case plots use
python method/run.py --plots
```

Use a virtual environment if desired. Run without Python's optimization flag so all numerical assertions remain active. The runner limits BLAS to one thread. Generated files go to `method/results/`. The optional plot pass may take longer than the frequency sweep. A solver-only timing test with three trials per method and grid can be run using `python method/run.py --repeat 3`. Times depend on hardware and libraries.

## What is independently computed?

| Paper | Entry point | Input and calculation | Check |
|---|---|---|---|
| Sec. 3, Fig. 7, Appendix B | [sampling.py](sampling.py) | Kaimal spectrum, spatial coherence, angular integration, rotation and mixed spectra at three shifts | Five complex analytical spectra on 48 frequencies and a plot against the six archived TD spectra |
| Sec. 3, Appendix C | [rotor.py](rotor.py) | 177 blade inputs, 1,948 rotor states and three output projections at 0.1 Hz | Hermitian positive semidefinite load spectrum for an illustrative coherent wind input |
| Secs. 2–4, Appendix A | [iteration.py](iteration.py), [inflow.py](inflow.py), [motion.py](motion.py) | Joint wind loads, rotor feedback, member and line drag, coupled sweep | Six platform spectra, complex 3P/6P amplitudes and windowed pitch and heave |
| Secs. 2–3, Appendix A | [solve.py](solve.py) | Coupled response by direct sparse solution, line condensation and fitted state space | Direct versus condensed complex responses, reconstructed six-component rotor impedance and timings |
| Appendix A, Fig. A.1 | [response.py](response.py) | Folded Hann windows on continuous spectra and deterministic amplitudes | Pitch and heave PSDs for all three methods against their respective archived curves |
| Secs. 4–5 | [drag.py](drag.py) | Illustrative two-coordinate floater and line model, independent wind and waves, relative velocity, drag iteration and modal checks | Direct versus condensed response at convergence, final spring force and modal damping |
| Secs. 3 and 6 | [verify.py](../verify.py), [plots.py](plots.py) | Six exported TD spectra and one FD spectrum per channel | RMS, signed errors, exclusions, screened distributions and 41 case overviews |

**Scope.** Only the 22 MW Appendix A case is supplied at matrix level. The other operating points start at the spectral level. The public code does not regenerate nonlinear time histories, the turbine equilibrium, aerodynamic or structural Jacobians, or full-farm input fields. The independent iteration computes wind factors and drag slopes. Only the separate timing exercise uses frozen load factors and converged damping. The standalone drag example uses specified illustrative coefficients and continuous excitation only. It does not reproduce the full-scale damping breakdown or certify the stability of the benchmark.

## Wind sampling

For Fig. 7 the mean speed is 16 m/s, intensity 4%, both length scales 340.2 m and rotor frequency 0.11774964902197106 Hz (7.065 rpm rounded). The angular quadrature uses 512 samples and orders −48 through 48. Two blade points start at the same azimuth, at radii 60 and 80 m. The tower point is 65 m below the axis. The phase of the mixed spectrum is evaluated at the tower frequency. The two nonzero shifts have opposite quadrature signs.

The archived array in `inputs/sampling.npz` contains f in Hz, five reference spectra fd and six estimates td in the same order. Columns correspond to frequencies. The rows are the 60 m auto-spectrum, the 60/80 m cross-spectrum and blade–tower spectra for k = 0, +1, −1. Only f enters the analytical calculation. The optional averaging example uses two equal weights and exports the average PSD and both complex cross-spectra following Eq. (B.14). It illustrates the input correlation before controller filtering.

## From wind coherence to platform spectra

Run `python method/run.py --case22` for the independent calculation. It reads only `inputs/case22.npz` and `inputs/rotor.npz` before convergence. It never reads the frozen timing input `support.npz`. It reads the six-coordinate check arrays and the TD comparison CSV only in the final reporting step.

![Comparison and convergence](../supplement/iteration.png)

1. **Wind.** The operating case uses 16 m/s and 10% turbulence intensity. Compute the longitudinal Kaimal spectrum and IEC coherence in the plane normal to the wind, with both lengths equal to 340.2 m. The production grid uses 96 azimuth samples, orders −12 to 12 and eight interpolation intervals per octave of the coherence decay rate. The higher-order Fig. 7 check has its own settings.
2. **Rotor.** At each frequency and each shift k = −1, 0, 1, solve the rotating state equation for two output rows. The three blades share 59 radii but retain their own initial phases. Use the hub-frame projectors L and H and then the installed hub map exactly once. Apply the same projected gain to both the rotating auto-spectrum and the rotating–fixed cross-spectrum.
3. **Support.** Combine the six tower-top loads and 29 tower station winds into a joint complex spectrum. Project to 16 generalized forces before factorization. This gives 16 wind columns instead of the 26 used for the timing exercise, which retains extra rows for load recovery. Compare covariance matrices, not individual factor columns. The upper motion impedance is rebuilt from the shifted states and mapped to the support. The structure array excludes that contribution.
4. **Sea and drag.** The non-drag wave force contains the potential and member inertia terms. The wave velocities and the line pressure gains supply the remaining node terms. This archive uses the original member midpoint convention, with 74 member and end-face locations, 56 wet, and 153 line nodes. Mean current is zero. No separate empirical quadratic body damper is active in this configuration. Structural, radiation and intrinsic line damping remain active from the first sweep.
5. **Iteration.** Start with zero additional drag. Update the axial and transverse slopes using the local relative velocity covariance. The transverse expectation uses 256 angular points. Apply each new tangent to both the dynamic stiffness and the wave excitation. Condense 441 internal translations to nine fairlead translations for every frequency and update. Recover free-node motion from the fairlead motion and direct wave forcing. Subtract the complex point velocity from the local fluid velocity before computing the covariance. Wind and wave columns are independent. The deterministic 3P and 6P peak amplitudes enter with half weight in the variance.
6. **Stopping criterion.** Relax the member and line covariances with a factor of 0.35. Track the relative Euclidean change of the support velocity covariance, member covariances, line covariances and six platform spectra, normalized by the larger successive norm. Stop when all four are at most 0.01. The reference took 27 updates after the initial sweep. The largest final change was 0.00880. This residual is a numerical stopping criterion, not a prediction error against TD.

### Input and output boundary

`case22.npz` supplies the operating-point structure and geometry, radiation and other fixed water terms, non-drag wave forcing, local water velocity factors, member maps, line pressure gains, drag coefficients, local axes, connectivity and intrinsic line matrices. The archived deterministic tower-top harmonics from shear, tower shadow and gravity are supplied as complex amplitudes. Their generation, hydrodynamic coefficient generation and the original nonlinear time simulations are outside this calculation.

The output folder contains the following files.

- `iteration.csv` gives the four convergence measures per update. Compare with [the reference history](../supplement/iteration.csv).
- `coupled.npz` gives f in Hz, wind and wave platform PSDs, the initial continuous platform spectrum, line frequencies and complex amplitudes, and the six-by-six turbulent tower-top load spectrum. These are SI quantities, with angles in radians. The coordinate order is surge, sway, heave, roll, pitch, yaw. Load order is Fx, Fy, Fz, Mx, My, Mz.
- `platform.csv` gives the six spectra after 600 s Hann windowing, in m²/Hz and deg²/Hz. The script checks each continuous spectrum and each pair of complex harmonic amplitudes using relative Euclidean tolerance 1e−6. It checks windowed pitch and heave separately against the archived condensed solution.
- `iteration.png` compares the iterated solution to the TD mean and range, and shows the unwindowed continuous pitch spectrum before and after iteration.

## Frozen-coefficient timing benchmark

The 22 MW case uses 16 m/s, 10% turbulence intensity, Hs = 2.60 m, Tp = 9.50 s and a 30° wave heading relative to wind. SI inputs use exp(iωt). There are 900 positive continuous bins and two deterministic lines. The coarse run selects alternate continuous bins and both lines. Equivalent damping is fixed at the fine-grid values. The Fig. 7 wind check uses a different intensity.

1. At s = iω, form the line blocks Z = K + sC + s²M. Subscripts b and f denote fairlead translations and internal node coordinates. J maps the 16 support coordinates to the nine boundary coordinates. P maps them to the six tower-top coordinates.
2. Solve Zff against [Zfb, Ff] together. The contribution to the support is Jᵀ(Zbb − Zbf Zff⁻¹ Zfb)J. The force contribution is Jᵀ(Fb − Zbf Zff⁻¹ Ff). The implementation uses banded solves. The direct reference retains all 441 internal coordinates.
3. Add the support and water impedances. The archived dry block already includes Pᵀ Zrotor P. The fitted branch subtracts this term exactly once, then closes the six motion feedback channels using all three shifted rotor blocks. The water fit uses eight negative real poles and residual weights 1/ω². This gives 1,042 support, line and water states plus 3 × 1,948 rotor states. The state-space fit is approximate. Its error against the direct method differs from the reproduction error against its own published curve.
4. The first 26 forcing columns are joint wind factors. The next column is an independent wave input. The last column contains coherent periodic forcing. Sum squared magnitudes over only the first 27 columns. Retain the last complex amplitude for spectral windowing. Fig. A.1 uses the TD mean and range in [appendix-A.csv](../supplement/appendix-A.csv) for comparison. Archived FD columns are used only for validation.

### Numeric files

- **inputs/rotor.npz** contains the rotor matrix A in complex Schur form, transformed B and C, feedthrough D, rotation frequency freq in Hz and harmonic projectors orders, left and right. The motion calculation reuses A with L, H, inputs, fixed, output, hub and nacelle maps, direct terms, control, mass and extra installation terms.
- **inputs/support.npz** contains angular frequencies w, maps J and P, dry, rotor and water impedances, wind, force, periodic, line_b and line forcing, and the wave column index. The first axis of bb, bf, fb and ff indexes K, C and M. The sparse ff entries share CSC indices idx and column offsets ptr.
- **inputs/check.npz** contains reference frequency grids, platform PSDs and line amplitudes. These are used only after solving.
- **results/coarse.npz** and **results/comparison.npz** contain w, unwindowed PSDs, complex harmonic amplitudes and timing rows (setup, sweep, total seconds). The scripts time the coupled solution from exported inputs. Rotor preparation and excitation assembly costs in the paper cannot be inferred from these wall times.

### Numerical checks

The direct and condensed global complex response difference must be below 1e−7 in relative Euclidean norm. Each windowed curve must match its own archived curve to within 1e−5 in relative Euclidean norm. The two plots are regenerated from numeric data, with local typography and layout. For a fast data-only check, use `python verify.py`.

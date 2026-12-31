# OffshoreWind-FD

Companion software and response spectra for **A dynamic substructuring method for frequency-domain analysis of offshore wind turbines: Formulation, stability and applicability** by Wenxi Shao and Zhengshun Cheng.

[22 MW numerical benchmark](method/README.md) · [Case register](cases.csv) · [Seed register](seeds.csv) · [Damping contributions](damping.csv) · [Error statistics](floating_summary.csv)

Download and extract the repository, then open **index.html** locally. Select a turbine, wind speed, channel and frequency range. Each chart compares the frequency-domain (FD) prediction with the mean of six nonlinear time-domain (TD) spectra. Shading shows the pointwise seed range. The links below also work directly on GitHub.

[Download the complete comparison package](https://github.com/SSWenXi/OffshoreWind-FD/archive/refs/heads/main.zip) · [Computational cost](#computational-cost) · [Fixed-support thrust](#fixed-support-thrust)

## Computational cost

For the 29 stable floating cases, one FD analysis averaged **51.23 s**. A single nonlinear TD realization averaged **1,802.89 s**. The six TD realizations together took **211.1 times** the FD compute time. These are summed job durations on the same server, not parallel wall time. The counts in parentheses are operating points.

| Mean time per case (s) | 5 MW (9) | 15 MW (10) | 22 MW (10) | All (29) |
| --- | ---: | ---: | ---: | ---: |
| TD, one seed | 1595.56 | 1593.68 | 2198.69 | 1802.89 |
| TD, six seeds | 9573.39 | 9562.07 | 13192.14 | 10817.33 |
| FD, static equilibrium | 1.18 | 1.05 | 1.35 | 1.19 |
| FD, linearization | 2.08 | 2.18 | 4.70 | 3.02 |
| FD, condensation | 14.86 | 20.72 | 31.71 | 22.69 |
| FD, coupled solution | 9.92 | 12.46 | 18.12 | 13.62 |
| FD, stability and damping | 5.44 | 5.93 | 13.70 | 8.46 |
| FD, setup and output | 2.29 | 2.31 | 2.15 | 2.25 |
| FD, total | 35.77 | 44.65 | 71.73 | 51.23 |

[Case timings](Design_cost_by_case.csv) · [Stage timers](FD_stage_timers.csv) · [Reproduce the means](check_times.py)

Each TD realization covers 4,200 s. The TD timings exclude wind generation and spectral processing. FD timings include static trim, stability checks, damping iterations and spectral export. The independent Appendix A matrix benchmark is timed separately.

## Reproduce the analysis

From the repository root in a Python 3.12 environment, run

```sh
python -m pip install -r method/requirements.txt
python verify.py
python check_times.py
python check_fig13.py
python method/run.py --plots
```

The first check recomputes the RMS errors and screening statistics. The full run also computes rotating wind spectra, rotor loads, motion feedback, equivalent drag and the coupled response from exported numerical inputs. It compares three solution methods and writes regenerated plots to `method/results/plots/`. To run only the coupled drag iteration, use `python method/run.py --case22`.

**Appendix A** uses an independent 22 MW benchmark at 16 m/s with waves at 30° to the wind. This is the case supplied at matrix level. The 41 comparisons below begin with archived spectra. Reproducing their statistics and figures does not require the private PyWind solver. The archive excludes solver source, third-party model decks, raw wind fields and time histories.

## Floating turbines

[Timing by case](Design_cost_by_case.csv) · [Mean times](Table5.csv) · [Validation notes](README.txt) · [Stability checks](poles.csv)

The 30 floating FD cases use joint rotor and controller trim, followed by support equilibrium. A quasi-static fairlead stiffness correction replaces the zero-frequency mooring contribution while preserving the dynamic increment.


Wind and waves are aligned. The [5 MW](inputs/5MW.json), [15 MW](inputs/15MW.json) and [22 MW](inputs/22MW.json) files specify the case settings and operating points. Each TD record spans 4200 s at 0.01 s. After removing 600 s, eleven overlapping 600 s Hann windows give spectra at 1/600 Hz spacing. Responses cover platform motion, tower-base loads, nacelle accelerations, fairlead tensions and generator power.

The [band table](floating_rms.csv) retains all 30 cases for inspection. The 5 MW case at 14 m/s has negative equivalent pitch damping (−2.64% at 0.03853 Hz) and is excluded from aggregate errors. Stability uses zero-frequency added mass. Response calculations retain frequency-dependent hydrodynamics. For each band the TD variance must exceed 10% of the channel total. Across 29 retained cases and 19 channels, 518 of 551 full-band RMS errors fall within ±20%. The median absolute error is 3.81% and the 90th percentile is 17.15%.

CSV frequencies are in Hz. PSD units are the squared channel unit per Hz, using m, deg, MN, MN·m, m/s² and MW. TD_mean averages PSDs before integration. The signed error is 100 × (FD RMS / TD RMS − 1). Damping columns ending in `_pct` give ratios in percent and `_pp` gives increments in percentage points.

| Turbine | Wind (m/s) | TI (%) | Status | Overview | Spectra |
|---|---:|---:|---|---|---|
| 5 MW | 6.0 | 15.0 | Retained | [Plot](plots/floating-5MW-U6.png) | [CSV](data/floating-5MW-U6.csv) |
| 5 MW | 8.0 | 15.0 | Retained | [Plot](plots/floating-5MW-U8.png) | [CSV](data/floating-5MW-U8.csv) |
| 5 MW | 9.0 | 15.0 | Retained | [Plot](plots/floating-5MW-U9.png) | [CSV](data/floating-5MW-U9.csv) |
| 5 MW | 10.6 | 10.0 | Retained | [Plot](plots/floating-5MW-U10.6.png) | [CSV](data/floating-5MW-U10.6.csv) |
| 5 MW | 12.0 | 10.0 | Retained | [Plot](plots/floating-5MW-U12.png) | [CSV](data/floating-5MW-U12.csv) |
| 5 MW | 14.0 | 10.0 | Unstable pitch | [Plot](plots/floating-5MW-U14.png) | [CSV](data/floating-5MW-U14.csv) |
| 5 MW | 16.0 | 10.0 | Retained | [Plot](plots/floating-5MW-U16.png) | [CSV](data/floating-5MW-U16.csv) |
| 5 MW | 18.0 | 10.0 | Retained | [Plot](plots/floating-5MW-U18.png) | [CSV](data/floating-5MW-U18.csv) |
| 5 MW | 21.0 | 10.0 | Retained | [Plot](plots/floating-5MW-U21.png) | [CSV](data/floating-5MW-U21.csv) |
| 5 MW | 24.0 | 10.0 | Retained | [Plot](plots/floating-5MW-U24.png) | [CSV](data/floating-5MW-U24.csv) |
| 15 MW | 6.0 | 15.0 | Retained | [Plot](plots/floating-15MW-U6.png) | [CSV](data/floating-15MW-U6.csv) |
| 15 MW | 8.0 | 15.0 | Retained | [Plot](plots/floating-15MW-U8.png) | [CSV](data/floating-15MW-U8.csv) |
| 15 MW | 9.0 | 15.0 | Retained | [Plot](plots/floating-15MW-U9.png) | [CSV](data/floating-15MW-U9.csv) |
| 15 MW | 10.6 | 10.0 | Retained | [Plot](plots/floating-15MW-U10.6.png) | [CSV](data/floating-15MW-U10.6.csv) |
| 15 MW | 12.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U12.png) | [CSV](data/floating-15MW-U12.csv) |
| 15 MW | 14.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U14.png) | [CSV](data/floating-15MW-U14.csv) |
| 15 MW | 16.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U16.png) | [CSV](data/floating-15MW-U16.csv) |
| 15 MW | 18.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U18.png) | [CSV](data/floating-15MW-U18.csv) |
| 15 MW | 21.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U21.png) | [CSV](data/floating-15MW-U21.csv) |
| 15 MW | 24.0 | 10.0 | Retained | [Plot](plots/floating-15MW-U24.png) | [CSV](data/floating-15MW-U24.csv) |
| 22 MW | 6.0 | 15.0 | Retained | [Plot](plots/floating-22MW-U6.png) | [CSV](data/floating-22MW-U6.csv) |
| 22 MW | 8.0 | 15.0 | Retained | [Plot](plots/floating-22MW-U8.png) | [CSV](data/floating-22MW-U8.csv) |
| 22 MW | 9.0 | 15.0 | Retained | [Plot](plots/floating-22MW-U9.png) | [CSV](data/floating-22MW-U9.csv) |
| 22 MW | 10.6 | 10.0 | Retained | [Plot](plots/floating-22MW-U10.6.png) | [CSV](data/floating-22MW-U10.6.csv) |
| 22 MW | 12.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U12.png) | [CSV](data/floating-22MW-U12.csv) |
| 22 MW | 14.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U14.png) | [CSV](data/floating-22MW-U14.csv) |
| 22 MW | 16.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U16.png) | [CSV](data/floating-22MW-U16.csv) |
| 22 MW | 18.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U18.png) | [CSV](data/floating-22MW-U18.csv) |
| 22 MW | 21.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U21.png) | [CSV](data/floating-22MW-U21.csv) |
| 22 MW | 24.0 | 10.0 | Retained | [Plot](plots/floating-22MW-U24.png) | [CSV](data/floating-22MW-U24.csv) |

## Fixed-support thrust

At 9 m/s, retaining the blade–controller wind cross-terms reduced the absolute thrust RMS error below 0.05 Hz from **18.8% to 5.7%**. Both input auto-spectra were held fixed. [Comparison data](supplement/thrust_9ms_cross_terms.csv) · [Seed checks](supplement/fixed_run_checks.csv)

![Thrust spectra at 9, 12 and 18 m/s](plots/thrust-comparison.png)

Across 11 wind speeds, the median absolute RMS errors were 6.1% at low frequencies, 6.1% in the broadband remainder, 7.7% near 3P and 4.1% near 6P.

![Signed thrust RMS errors by wind speed and band](plots/thrust-errors.png)

The 22 MW turbine has fixed support and 10% turbulence intensity. Both models include Øye dynamic inflow, HGM dynamic stall, wind shear and tower shadow. Each TD realization retains 1200 s after a 90 s transient. The [four-band errors](thrust_rms.csv) use the sum of included PSD bins divided by 600 for the variance. Use the inclusive bin centers listed in the table and omit the 3P and 6P bins from the broadband integral. Harmonic integration bounds account for both FD and mean TD speeds. The viewer uses wider windows for visual inspection. The fixed-support study is separate from the floating stability screen.

| Turbine | Wind (m/s) | TI (%) | Status | Overview | Spectra |
|---|---:|---:|---|---|---|
| 22 MW | 7.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U7.png) | [CSV](data/fixed-22MW-U7.csv) |
| 22 MW | 9.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U9.png) | [CSV](data/fixed-22MW-U9.csv) |
| 22 MW | 10.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U10.png) | [CSV](data/fixed-22MW-U10.csv) |
| 22 MW | 10.6 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U10.6.png) | [CSV](data/fixed-22MW-U10.6.csv) |
| 22 MW | 12.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U12.png) | [CSV](data/fixed-22MW-U12.csv) |
| 22 MW | 14.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U14.png) | [CSV](data/fixed-22MW-U14.csv) |
| 22 MW | 16.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U16.png) | [CSV](data/fixed-22MW-U16.csv) |
| 22 MW | 18.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U18.png) | [CSV](data/fixed-22MW-U18.csv) |
| 22 MW | 20.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U20.png) | [CSV](data/fixed-22MW-U20.csv) |
| 22 MW | 21.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U21.png) | [CSV](data/fixed-22MW-U21.csv) |
| 22 MW | 24.0 | 10.0 | Thrust comparison | [Plot](plots/fixed-22MW-U24.png) | [CSV](data/fixed-22MW-U24.csv) |

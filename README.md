# OffshoreWind-FD

Companion software and response spectra for **A dynamic substructuring method for frequency-domain analysis of offshore wind turbines: Formulation, stability and applicability** by Wenxi Shao and Zhengshun Cheng.

[22 MW numerical benchmark](method/README.md) · [Case register](cases.csv) · [Seed register](seeds.csv) · [Damping contributions](damping.csv) · [Error statistics](floating_summary.csv)

Download and extract the repository, then open **index.html** locally. Select a turbine, wind speed, channel and frequency range. Each chart compares the frequency-domain (FD) prediction with the mean of six nonlinear time-domain (TD) spectra. Shading shows the pointwise seed range. The links below also work directly on GitHub.

![Fixed-support axial thrust at 16 m/s](plots/fixed-22MW-U16.png)

## Reproduce the analysis

From the repository root in a Python 3.12 environment, run

```sh
python -m pip install -r method/requirements.txt
python verify.py
python method/run.py --plots
```

The first check recomputes the RMS errors and screening statistics. The full run also computes rotating wind spectra, rotor loads, motion feedback, equivalent drag and the coupled response from exported numerical inputs. It compares three solution methods and writes regenerated plots to `method/results/plots/`. To run only the coupled drag iteration, use `python method/run.py --case22`.

**Appendix A** uses an independent 22 MW benchmark at 16 m/s with waves at 30° to the wind. This is the case supplied at matrix level. The 41 comparisons below begin with archived spectra. Reproducing their statistics and figures does not require the private PyWind solver. The archive excludes solver source, third-party model decks, raw wind fields and time histories.

## Floating turbines

Wind and waves are aligned. The [5 MW](inputs/5MW.json), [15 MW](inputs/15MW.json) and [22 MW](inputs/22MW.json) files specify the case settings and operating points. Each TD record spans 4200 s at 0.01 s. After removing 600 s, eleven overlapping 600 s Hann windows give spectra at 1/600 Hz spacing. Responses cover platform motion, tower-base loads, nacelle accelerations, fairlead tensions and generator power.

The [band table](floating_rms.csv) retains all 30 cases for inspection. The 5 MW case at 14 m/s has negative equivalent pitch damping (−2.42% at 0.03853 Hz) and is excluded from aggregate errors. Stability uses zero-frequency added mass. Response calculations retain frequency-dependent hydrodynamics. For each band the TD variance must exceed 10% of the channel total. Across 29 retained cases and 19 channels, 511 of 551 full-band RMS errors fall within ±20%. The median absolute error is 4.25% and the 90th percentile is 17.31%.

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

The 22 MW turbine has fixed support and 10% turbulence intensity. Each TD realization provides 1200 s. The [four-band errors](thrust_rms.csv) use the sum of included PSD bins divided by 600 for the variance. Use the inclusive bin centers listed in the table and omit the 3P and 6P bins from the broadband integral. Harmonic integration bounds account for both FD and mean TD speeds. The viewer uses wider windows for visual inspection. The fixed-support study is separate from the floating stability screen.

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

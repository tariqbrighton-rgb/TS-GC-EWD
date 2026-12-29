# 4. Reproduce the experiments

Each experiment has its own folder in `matlab/experiments`. Before you run a script, set `TSGCEWD_DATA` ([step 2](02_installation.md)) and add the shared functions:

```matlab
addpath('matlab/core'); addpath('matlab/third_party');
```

The first lines of each script list its options. Where a script has a mode argument, start with `'preflight'` (checks files and settings only), then `'pilot'` (a few participants), then `'full'`.

## Experiments

| No. | Question | Folder | Start with |
|---|---|---|---|
| 1 | Recovery of known sources | `exp01_synthetic`; held-out trials in `rev01_synthetic_heldout` | `RUN_JNE_R01.m` |
| 2 | Sources that are close in frequency | `exp02_close_frequencies` | `RUN_EXPERIMENT_D.m` |
| 3 | China, five time windows | `exp03_china_windows` | `RUN_CHINESE_MI_ALL25.m` |
| 4 | Austria, session to session | `exp04_austria_sessions` | `RUN_BCI_IV2A_ALL9_TSGCEWD_V2_QC.m` |
| 5 | Netherlands, held-out runs and pre-cue control | `exp05_netherlands_runs` | `RUN_LEEUWIS2021_NL_TSGCEWD_V3_FULL55_NEGCTRL.m` |
| 6 | Germany IVa, hand against foot | `exp06_germany_hand_foot` | `main_06_...m` |
| 7 | Main benchmark, 94 participants | `exp07_benchmark` | `RUN_EXPERIMENT_B.m`, `RUN_EXPERIMENT_E.m` |
| 8 | Boundary rules | `exp08_boundary_controls` | `RUN_EXPERIMENT_C.m` |
| 9 | Which mode the decoder relies on | `exp09_mode_reliance` | `RUN_EXPERIMENT_G.m` |
| 10 | Boundary moved to 13 or 18 Hz | `exp10_boundary_policy` | `RUN_EXPERIMENT_H.m` |
| 11, 13 | Beta lateralisation, before and after decomposition | `exp11_...`, `exp13_...` | one script each |
| 12, 14, 15 | Time window, processing context, repeated training | `exp12_...`, `exp14_...`, `exp15_...` | one script each |
| 16, 17 | New session and new run | `exp16_17_new_recordings` | `RUN_EXPERIMENT_L_FIXED.m` |
| 18 | Transfer between cohorts | `exp18_cohort_transfer` | `RUN_EXPERIMENT_M_ZERO_SHOT.m` |
| 19 | Chinese cohort from the raw recordings | `exp19_china_raw` (read `PROTOCOL.md` first) | `X19_prep`, then `X19_eval`, `X19_phys`, `X19_transfer` |

The original script of the Chinese five-window analysis in Experiment 3 was not recovered. The folder holds the closest archived version.

## Additional analyses of the revision

| Folder | Analysis |
|---|---|
| `rev01_synthetic_heldout` | Experiment 1 scored on independent trials; 12 extended scenarios |
| `rev02_weight_sensitivity` | Exponents and mixing weights |
| `rev03_eeg_ablation` | Component ablation in 94 participants |
| `rev04_electrode_sets` | 7, 16, original and all channels |
| `rev05_physiology_spectra` | Physiology in 64 participants, periodic peaks (IRASA) |
| `rev06_windows_timing` | Netherlands time windows; computing time |
| `rev07_candidate_scaling` | Versions 1.0 and 1.1 of the learner |

Some of these folders contain a zip file with archived results that the script compares with. Unpack it in the same folder before you run the script.

## Statistics and figures

The figures need only the CSV files in `results/figure_data`:

```
python python/figures/make_figures.py                  # all figures, into python/figures/out
python python/figures/make_figures.py bench physio     # only some of them
```

The scripts in `python/analysis` compute the statistics from the full output of the MATLAB runs. Set `TSGCEWD_RESULTS` to the folder with these outputs. They are kept as a record; to check a number, the CSV files are the quickest way.

## Version of the learner

The article was calculated with version 1.0. `matlab/core/estimateKandPeaks_CSPMD.m` contains both versions. The settings of the article (`EXPERIMENT_B_CONFIG.m`) select version 1.0 with `cfg.candidateScaling = 'minmax'`; without this line, version 1.1 is used. The other experiment scripts contain their own copy of version 1.0. Experiment 1 uses its own learner (`R01_LEGACY_ENGINE.m`), which was not changed. The comparison of the two versions is in `matlab/experiments/rev07_candidate_scaling`, and its results are in `results/candidate_scaling`.

## Do the three languages agree?

```
python tests/test_languages.py --browser
```

The option `--browser` needs Chrome or Edge; leave it out to compare Python only. In MATLAB, `tests/test_input_checks.m` tests the input checks.

This compares Python and the browser version with stored MATLAB results for 12 peak patterns and one two-class recording. `tests/make_reference.m` calculates the MATLAB results again.

## Expected values

| Command | Expected result |
|---|---|
| `RUN_JNE_R01('full')` | TS-GC-EWD: 73 of 80 runs with the exact count, mean source correlation 0.9635, mean IF error 0.574 Hz. Compare with `results/synthetic_heldout/trials.csv` |
| `X19_transfer(S,'1.0',out)` | 354 participant values, equal to `results/figure_data/x19_transfer.csv` |
| `python tests/test_languages.py --browser` | `ALL EQUAL` |

## What was tested in this repository

The examples, the figure script, the tests, the held-out synthetic benchmark (without MEMD and MVMD) and the cohort transfer of Experiment 19 were run from a copy of this folder on 27 December 2026 (MATLAB R2025a, Python 3.13). In `RUN_JNE_R01.m`, the search for MEMD and MVMD and the way files are saved were changed, and the archived correction for a single source was put back. In the other experiment scripts only the paths were changed after the archived runs; the other experiments were not run again from this folder.
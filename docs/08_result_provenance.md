# Result provenance and protocol distinctions

The revised manuscript is under review. The [first-version preprint](https://doi.org/10.5281/zenodo.24555865) and [v1.1.0 software archive](https://doi.org/10.5281/zenodo.25753721) are versioned records. The comparisons below refer to specific datasets, learners, metrics and scoring protocols.

| Result | Unit and protocol | Record |
| --- | --- | --- |
| 78/80 (97.50%) | Correct mode count in the original simulation, scored on a trial used for learning. | Original preprint and archived [Figure 3](../results/figure_data/) inputs |
| 73/80 (91.25%) | Complete exact-count recovery on three held-out trials per run, eight synthetic scenarios and ten seeds each. Experiment 1 synthetic learner, min–max candidate scaling. Mean source correlation 0.964 assigns zero to a missed source. | [Trial-level results](../results/synthetic_heldout/trials.csv), [run-level results](../results/figure_data/synthetic_runs.csv) |
| 52/80 (65.0%) | Paired scaling sensitivity run on the Experiment 1 synthetic configurations. Relative-to-best scaling, as used in 1.1, was applied to the synthetic learner. The 80 matched scenario–seed keys under min–max give 73/80. The headline manuscript benchmark uses min–max. | [Paired run CSV](../results/candidate_scaling/native_old_new.csv), [sensitivity runner](../matlab/experiments/rev07_candidate_scaling/synthetic_v1.1/RUN_JNE_R01.m) |
| 75/80 | Lower instantaneous-frequency error than MVMD with independent mode-count search, after averaging three test trials per run, using the min–max learner. Medians were 0.186 and 0.386 Hz. Means were 0.574 and 0.508 Hz. | [Paired run-level results](../results/figure_data/synthetic_runs.csv), columns `Scenario`, `Seed` and `LegacyIFRMSE` |
| 52/80 against adapted MEWT | Lower instantaneous-frequency error than adapted MEWT in the same min–max frequency comparison. This uses a different metric and comparator from the scaling sensitivity run. | [Paired run-level results](../results/figure_data/synthetic_runs.csv), method `MEWT-like` |

For trial-wise methods, count a complete recovery only when all three trials have `ExactK = 1`. For example, the MVMD search recovered the exact count on 134/240 individual trials (55.83%) and all three trials in 42/80 runs. Results characterise the scenarios and protocols evaluated. Generalisation to other sensors, populations or trial structures requires further validation.

## Recorded EEG and replay

- The main benchmark comprises 94 participants and 4,700 within-participant folds per configuration. Balanced accuracy averages class-wise recall. The two-band TS-GC-EWD and matched MVMD means were 62.2% and 56.2%, respectively. The paired difference was +6.0 points (95% CI 4.4 to 7.6). Simple CSP reached 63.7%.
- Python–MATLAB numerical comparison covers 18,800 fits across two scaling rules and two mode-count settings. Mode counts and fallback status agreed in all fits. The largest recorded boundary difference was about 1e-6 Hz, and 11 fits had a different balanced accuracy. The browser is checked separately against reference fixtures. [Cross-language CSV](../results/language_check/summary.csv)
- Causal replay uses recorded PhysioNet data from 109 participants and a separate 9-participant BCI Competition IV 2a session-transfer experiment. In the 109-participant v1.1 replay at 4 s after cue, causal versus offline balanced accuracy was 62.68% versus 61.21%. The paired difference was +1.47 points (95% CI −1.23 to +4.17). The interval includes zero. [Replay CSV](../results/live_and_networks/replay_summary.csv)
- The raw reprocessing case study uses 28 participants. The main benchmark includes a 25-participant subset from that source dataset. The case study traces a narrow 24 Hz component to processing order in the examined recordings. [Resampling analysis](06_resampling_artefact.md)

## Timing and numerical precision

- In the held-out simulation, mean TS-GC-EWD timing was 0.156 s for learning on 40 trials and processing one new trial. The independently searching MVMD configuration took 11.058 s for one new trial, around 71 times as long in this setup. The workloads, mode-count policies and measured timing scope matter. [Benchmark explorer](https://tariqbrighton-rgb.github.io/tsgcewd/performance.html#speed)
- The neural-network training timing is a separate four-participant, single-CPU-core comparison. The associated EEG classification benchmark comprises 94 participants.
- Selected arithmetic inputs were quantised in software. At 16 bits, 13,542 of 13,553 decisions agreed with the floating-point reference. Filtering and final scoring still used floating point. The workload estimates and replay support future processor experiments. Physical latency, power, full fixed-point execution and field performance remain to be measured. [Computing and precision guide](07_compute_and_precision.md)

## Documentation clarification

Earlier summaries used “65.0% in v1.1” without always naming the synthetic sensitivity configuration. The number is retained and explicitly tied to the paired relative-scaling experiment. Historical results, figures, CSV values and release archives are retained.

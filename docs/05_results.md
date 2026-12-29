# 5. Results in figures

Dots are participants or runs. Diamonds with bars are means with 95% confidence intervals.

## Known sources

![Synthetic signals](figures/fig03_synthetic_independent.png)

TS-GC-EWD finds the correct number of modes in 73 of 80 runs (91.25%), scored on trials that were not used for learning. The original evaluation scored a learning trial and gave 78 of 80 (97.50%). MVMD with its own search recovers the sources slightly better on average (mean correlation 0.977 against 0.964, a missed source counts as zero), but finds the correct number in only 55.83% of the test trials (all three in 42 of 80 runs) and takes about 71 times as long. The count of TS-GC-EWD depends on the scaling of the candidate peaks: with the scaling of version 1.1 the simulation version is right in 65.0%. See the [change log](../CHANGELOG.md).

## Main benchmark

![Benchmark](figures/fig04_benchmark_participants.png)

TS-GC-EWD is clearly better than MVMD. It is not better than CSP or than simple boundaries.

## Which components matter for decoding?

![Ablation](figures/fig05_real_eeg_ablation.png)

None of them changes the accuracy measurably. They change the partition, not the decoding.

## Why the fallback rule was used so often in the Chinese cohort

![Fallback](figures/fig06_fallback_24hz.png)

A narrow component at 24 Hz removed all other candidates. When the evidence around 24 Hz is bridged, fallback falls from 75.3% to 3.6% of folds.

## Which mode the decoder relies on

![Mode reliance](figures/fig07_mode_reliance.png)

## Physiology

![Physiology](figures/fig08_physiology.png)

## New recordings and other cohorts

![Generalisation](figures/fig09_generalisation.png)

## The Chinese cohort from the raw recordings

![Raw Chinese recordings](figures/fig10_china_reprocessed.png)

All 28 participants, 2,260 trials. Without the artefact, fallback falls from 89.4% to 26.4% of folds and the accuracy of Auto-K rises from 63.1% to 65.4%. CSP (67.6%) and the power quantile (66.8%) remain more accurate.
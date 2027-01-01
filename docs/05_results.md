# 5. Results in figures

Dots are participants or runs. Diamonds with bars are means with 95% confidence intervals.

## Known sources

![Synthetic signals](figures/fig03_synthetic_independent.png)

TS-GC-EWD finds the correct number of modes in 73 of 80 runs (91.25%), scored on trials that were not used for learning. The original evaluation scored a learning trial and gave 78 of 80 (97.50%). MVMD with its own search recovers the sources slightly better on average (mean correlation 0.977 against 0.964, a missed source counts as zero), but finds the correct number in only 55.83% of the test trials (all three in 42 of 80 runs) and takes about 71 times as long. Applying relative-to-best scaling to the synthetic learner in a paired sensitivity run yielded 52/80 (65.0%). The benchmark uses min–max scaling. The separate paired frequency-error comparison is documented with its run unit and comparator in the [result provenance note](08_result_provenance.md).

## Main benchmark

![Benchmark](figures/fig04_benchmark_participants.png)

Matched MVMD reached 56.2% balanced accuracy versus 62.2% for two-band TS-GC-EWD on 94 participants. Single-band CSP (63.7%) and a power-quantile split (63.3%) had higher mean balanced accuracy under the same benchmark.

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

All 28 participants, 2,260 trials. Without the artefact, fallback falls from 89.4% to 26.4% of folds and the balanced accuracy of Auto-K rises from 63.1% to 65.4%. CSP (67.6%) and the power quantile (66.8%) remain more accurate.
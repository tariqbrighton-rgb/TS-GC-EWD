# 1. The method in brief

![Overview](figures/fig01_method.png)

**Step 1. Three curves from the training trials.** For every frequency between 4 and 40 Hz the learner computes

- the normalised power, averaged over trials and channels;
- the cross-spectral concentration: the share of the strongest spatial component in the cross-spectral matrix;
- the trial stability: high when the power at this frequency varies little from trial to trial.

**Step 2. Consensus.** The three curves are scaled to 0-1 and multiplied with fixed exponents (0.65, 2.50 and 1.50).

**Step 3. Modes.** Peaks that persist when the curve is smoothed more and more become the mode centres. Their number is the mode count *K* (2 to 10).

**Step 4. Fallback.** Each candidate has a quality value. A candidate stays if it reaches 20% of the best one. Version 1.0 first scaled these values by min-max normalisation, so that the weakest candidate was always removed at this point and two clear peaks always led to a fallback. (The separate learner of Experiment 1 can restore a removed candidate if a gap of more than 11 Hz would remain.) Version 1.1 divides by the best value. The article uses version 1.0 (`scaling="minmax"` in Python, `cfg.candidateScaling = 'minmax'` in MATLAB, which is set in `EXPERIMENT_B_CONFIG.m`). If fewer than two peaks pass the test, a clustering rule sets the centres. The model then reports `fallback = true`. This is a record of how the partition was made, not a test for oscillations. Such a partition is usable, but its centres are not detected peaks.

**Step 5. Boundaries.** Each boundary is a weighted mean of the lowest part of the valley between two centres.

**Step 6. Filters.** One smooth filter per mode, the same for all channels. The squared gains add up to one. The band above 40 Hz is a residual and is not used.

**Step 7. Use.** The partition is now fixed and applied to new trials. In the article each mode is followed by common spatial patterns, log-variance features and ridge logistic regression, all fitted on training trials.

Two versions are used in the article: **Auto-K** (the learner chooses the mode count) and **K = 2**.

| Step | MATLAB (`matlab/core`) | Python (`python/tsgcewd`) |
|---|---|---|
| Curves and consensus | `learnTSGCEWDModel.m` | `model.evidence` |
| Modes and fallback | `estimateKandPeaks_CSPMD.m`, `evidenceClusterPeaks.m`, `mergeWeakOrShallowPeaks.m` | `learner.discover`, `learner.cluster` |
| Boundaries | `svmbBoundary.m` | `learner.svmb` |
| Filters | `buildTightFilters.m`, `applyTSGCEWDFilterBank.m` | `model.filter_bank`, `model.decompose` |
| Decoder | `trainCSP.m`, `trainPredictLogisticTrainOnly.m` | `model.ModeCSPClassifier` |
| Settings | `EXPERIMENT_B_CONFIG.m` | defaults of the functions |

With `scaling="minmax"`, the Python learner gives the same partition as MATLAB in all 4,700 folds of the benchmark, with the automatic mode count and with two modes. The same holds for version 1.1 in both languages. The fold-by-fold comparison is in `results/language_check`.

The decoder uses at most 50 features and at most half as many as there are training trials, ranked on the training trials only. The learner needs a sampling rate of at least 80.5 Hz, because the last mode ends at 40 Hz.
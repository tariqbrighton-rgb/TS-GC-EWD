# Change log

## Version 1.1 (27 December 2026)

**Learner.** Version 1.0 scaled the quality of the candidate peaks by min-max normalisation. The weakest candidate then had the value zero and was always removed, and two clear peaks always led to a fallback. Version 1.1 divides each value by the best one. In the EEG learner the prominence term is treated in the same way. No setting was added or tuned.

- Version 1.0 is still available: `TSGCEWD(fs, scaling="minmax")` in Python, `cfg.candidateScaling = 'minmax'` in MATLAB (set in `EXPERIMENT_B_CONFIG.m`), and `"minmax"` as the last argument of `TSGCEWD.fit` in the browser. The article uses version 1.0.
- EEG, 94 participants: 517 of 4,700 automatic and 73 of 4,700 two-mode partitions change. Mean balanced accuracy changes by -0.02 and -0.01 points.
- In a paired sensitivity run with the Experiment 1 *synthetic* learner, relative-to-best scaling gave 52/80 exact mode counts (65.0%) versus 73/80 with min–max scaling. The held-out manuscript benchmark retains min–max. See [result provenance](docs/08_result_provenance.md).

**Classifier in Python and in the browser.** At most 50 features, and at most half as many as training trials, are used, as in MATLAB. The Python solver now runs until it has converged. A feature that does not vary over the training trials is now left out, as in MATLAB. Python was compared with MATLAB on the 4,700 folds of the main benchmark, once for each version and for both settings of the mode count. Partition, mode count and fallback status were equal in all 18,800 fits. Accuracy was equal in 4,696 and 4,697 folds with the automatic mode count (versions 1.0 and 1.1) and in 4,698 folds with two modes (both versions); the other folds differ by one trial close to the decision limit.

**Licence.** The code, documentation and result files now have the MIT licence.

**Checks.** Missing values, a single class, constant signals, a single trial and sampling rates below 80.5 Hz now give a clear error message in all three languages. At lower rates the last boundary (40 Hz) would lie above half the sampling rate. `tests/test_languages.py` compares Python and the browser version with MATLAB.

**Experiment scripts.** `RUN_JNE_R01.m` finds MEMD and MVMD in `matlab/third_party` and runs without them if they are missing. The copy in this repository was an older one, which failed for the scenario with a single source; the correction that was already used for the archived results (runner revision 1.0.1) is now included. No result changes. `X19_transfer.m` finds its functions and takes the version of the learner as an argument.

**Results.** The complete trial-level record of the held-out synthetic benchmark was added (`results/synthetic_heldout`).

**Work, storage and whole-number arithmetic.** `python/live_and_networks/operation_count.py` calculates the work and the storage of the live version and counts the operations of the real program. `python/live_and_networks/low_precision.py` repeats the decisions of 94 participants with the main values rounded to 16 to 6 bits. With 16 bits, 13,542 of 13,553 decisions stayed the same. Both are software studies and not part of the article. No chip version exists. See `docs/07_compute_and_precision.md`.

**DOI.** This version is archived at https://doi.org/10.5281/zenodo.25753721.

**Repository.** The project website has its own repository (`tsgcewd`). The browser version of the method is in the folder `js`.

**Website.** The recorded-data causal replay (109 PhysioNet and 9 BCI Competition IV 2a participants) and the Trust Check (159 recordings) were tested again with version 1.1. Several sentences were corrected, and the video was recorded again.

## Version 1.0 (26 December 2026)

First version, used for all results of the article.
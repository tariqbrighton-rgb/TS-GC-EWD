# Experiment 1 on held-out trials

`trials.csv` is the complete record of the run of 11 December 2026: 8 scenarios x 10 seeds x 3 held-out trials x 6 methods = 1,440 rows. The three trials of a run are averaged before any statistic is calculated, so the unit is the run (n = 80 per method). These run means are in `results/figure_data/synthetic_runs.csv`.

| Column | Meaning |
|---|---|
| `ExactK` | 1 if the number of modes is correct |
| `SourceCorrAll` | Mean correlation with the true sources; a missed source counts as zero. TS-GC-EWD: 0.964 |
| `SourceCorrMatchedOnly` | The same over matched sources only. TS-GC-EWD: 0.982 |
| `LegacyIFRMSE`, `LegacyModeMixing`, `LegacySpectralLeakage` | Frequency error (Hz), mode-mixing index and leakage, defined as in the original benchmark |
| `BoundaryErrorHz` | Mean boundary error, defined only if the count is correct |

`MVMD-autoK` is MVMD with the mode count of TS-GC-EWD, `MVMD-oracleK` with the true count and `MVMD-Ksweep-unsupervised` with its own search.

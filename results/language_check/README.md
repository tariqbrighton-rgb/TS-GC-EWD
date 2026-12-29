# Python against MATLAB on recorded EEG

All 4,700 folds of the main benchmark (94 participants, 10 x 5 folds), with the automatic mode count and with two modes, for both versions of the learner. Each Python version is compared with the same MATLAB version. In the tables, `minmax` is version 1.0 and `relative` is version 1.1.

| File | Content |
|---|---|
| `summary.csv` | Number of equal folds and mean accuracy |
| `different_folds.csv` | The 11 fits with a different accuracy. `Margin` is the smallest distance of a test trial from the decision limit in Python |
| `folds.csv` | All 18,800 fits. Columns ending in `_m` are the MATLAB values; `bd` is the largest boundary difference in Hz |

The Python classifier is solved until it has converged, the MATLAB classifier stops earlier. This explains the small differences near the decision limit.

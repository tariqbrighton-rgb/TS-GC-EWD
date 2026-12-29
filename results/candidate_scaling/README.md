# Comparison of versions 1.0 and 1.1 of the learner

| File | Content |
|---|---|
| `folds_old_new.csv` | Balanced accuracy of all folds of the main benchmark, both versions |
| `participants_old_new.csv` | Means and fallback rates of the 94 participants (`_old` version 1.0, `_new` version 1.1), next to the other methods |
| `native_old_new.csv` | Experiment 1, simulation learner, 80 runs |
| `bridge_old_new.csv` | Extended synthetic scenarios, both learners |
| `peak_cases.csv` | Simple peak patterns, 20 runs each |

The scripts are in `matlab/experiments/rev07_candidate_scaling`. The folder `synthetic_v1.1` there contains the simulation learner with the new scaling. It is only for this comparison.
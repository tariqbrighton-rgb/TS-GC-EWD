# TS-GC-EWD

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25753721.svg)](https://doi.org/10.5281/zenodo.25753721) [![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

**Trial-Stable Graph-Coherence Empirical Wavelet Decomposition for motor-imagery EEG**

Code and results for the article *Trial-Stable Graph-Coherence Empirical Wavelet Decomposition for Motor-Imagery EEG: Structural Recovery and Preservation of Sensorimotor Beta Lateralisation* (manuscript under review). The first version of the article is available as a [preprint](https://doi.org/10.5281/zenodo.24555865).

**Project website:** https://tariqbrighton-rgb.github.io/tsgcewd/

TS-GC-EWD splits multichannel EEG into a small number of frequency modes. It learns the number of modes and their boundaries from the training trials, without class labels, and then applies the same filters to every channel and every new trial. Because the partition is explicit, one can check what it recovers, which mode a decoder uses, and whether a measured brain response is still present in a mode.

![Two partitions learned from recorded EEG](docs/figures/fig02_auto_k_examples.png)

*Two partitions learned from recorded EEG. Left: peaks found in the data. Right: a recording in which a 24-Hz artefact hides all other peaks, so that a fallback rule sets the partition and reports this.*

## Main results

| Question | Answer |
|---|---|
| Does it recover known sources? | Correct number of modes in 73 of 80 simulated runs (91.25%) scored on held-out trials, with a mean source correlation of 0.964 (a missed source counts as zero). In the original evaluation, scored on a learning trial, 78 of 80 (97.50%). The count depends on the scaling of the candidate peaks; with the scaling of version 1.1 it is 65.0% |
| Is it better than other decompositions? | About 6 percentage points more accurate than MVMD in 94 participants; no reliable difference from MEMD, at about 1/99 of the recorded computing work |
| Does it decode better than simple methods? | **No.** CSP is 1.5 points and a power-quantile boundary 1.1 points more accurate than the two-mode version |
| Does it keep the physiology? | Yes, the measured beta lateralisation is preserved, but simple boundaries that keep the beta band intact do this as well |
| Is it better than neural networks? | Not in accuracy. EEGNet was 0.6 and ShallowConvNet 1.7 points more accurate on average in 94 participants, not significant after Holm adjustment. TS-GC-EWD learned from one person more than 150 times faster on one processor core |
| Does it work on a live stream? | In replayed recordings of 109 people, 62.7% live and 61.2% with look ahead (version 1.1; difference 1.5 points, 95% CI -1.2 to 4.2). Not tested with a headset, users or patients |
| What did it reveal? | A 24-Hz artefact in a public dataset, created by resampling before the constant offset was removed |

All participants are shown in the figures, and the values behind each figure are in [`results/figure_data`](results/figure_data).

## Quick start

No EEG download is needed for the examples; they use simulated signals.

**Python** (3.9 or later)

```
pip install -r requirements.txt
python examples/demo.py
```

**MATLAB** (with the Signal Processing Toolbox and the Statistics and Machine Learning Toolbox; tested in R2025a)

```matlab
run('examples/demo.m')
```

Both print the learned modes and boundaries, and both decode 60 unseen trials. The boundaries agree between the two languages.

In your own Python code:

```python
from tsgcewd import TSGCEWD, ModeCSPClassifier

m = TSGCEWD(fs=100).fit(X_train)          # trials x channels x samples, no labels
print(m.boundaries_, m.fallback_)         # always look at the fallback flag
clf = ModeCSPClassifier().fit(m.transform(X_train), y_train)
y_hat = clf.predict(m.transform(X_test))
```

## Two versions

The article was calculated with version 1.0 of the learner. This repository contains version 1.1, which scales the candidate peaks differently. On EEG the two give almost the same results. The two versions can choose different boundaries, so compare results only between runs of the same version. Use `TSGCEWD(fs, scaling="minmax")` in Python to obtain version 1.0. In MATLAB, `cfg.candidateScaling = 'minmax'` selects version 1.0; it is set in the settings of the article (`EXPERIMENT_B_CONFIG.m`). Details: [change log](CHANGELOG.md).

## Step by step

1. [The method in brief](docs/01_method.md)
2. [Installation](docs/02_installation.md)
3. [Where to get the four public datasets](docs/03_data.md)
4. [How to reproduce each experiment and figure](docs/04_reproduce.md)
5. [Results in figures](docs/05_results.md)
6. [The 24-Hz resampling artefact, and how to avoid it](docs/06_resampling_artefact.md)

## What is in the repository

| Folder | Content |
|---|---|
| `matlab/core` | The learner, the filter bank, CSP, the classifier and shared functions |
| `matlab/experiments` | One folder per experiment (`exp01` to `exp19`) and per additional analysis (`rev01` to `rev07`) |
| `python/tsgcewd` | Python version of the learner, filter bank and decoder |
| `js` | JavaScript version of the learner and of the live decoder, as used on the project website |
| `python/live_and_networks` | Replay of the live version, neural networks, classifiers, operation count and decisions with whole-number arithmetic. The networks need `torch` and `braindecode` |
| `python/figures` | Draws the data figures of the article from the CSV files |
| `python/analysis`, `python/exp19` | Statistics and the analysis of the raw Chinese recordings |
| `results/figure_data` | Participant-level and run-level values behind the figures (CSV) |
| `results/live_and_networks` | Results of the live replay, the networks, the classifiers, the operation count and the whole-number arithmetic (CSV). The networks are reported in Supplementary Section S9.11; the live replay, the other classifiers, the operation count and the whole-number arithmetic are not part of the article |
| `results/candidate_scaling` | Comparison of versions 1.0 and 1.1 |
| `results/synthetic_heldout` | Experiment 1 on held-out trials: all 1,440 trial-level results |
| `results/language_check` | Python against MATLAB on all folds of the main benchmark, versions 1.0 and 1.1 |
| `tests` | Automatic comparison of the MATLAB, Python and browser versions |
| `examples` | Worked examples on simulated signals |
| `docs` | Step-by-step documentation |

## Limits

- The method always returns at least two modes, so it cannot decide whether an oscillation is present. The fallback flag is not such a test either: simulated noise without any oscillation gave a fallback in only one of ten runs.
- A selected centre is a frequency with stable, spatially concentrated power. It is not proof of a brain rhythm: about a quarter of the centres outside the Chinese cohort matched an independent spectral peak.
- The filters of the paper are zero-phase and work on whole trials. The live version (`python/tsgcewd/live.py`) uses causal filters. It was tested on replayed recordings, not with a headset, users or patients.
- The EEG recordings are not included. MEMD and MVMD are third-party code and are not included either (see [`matlab/third_party`](matlab/third_party/README.md)).

## Authors

Muhammad Tariq Sadiq and Rab Nawaz (University of Essex, UK), Hesam Akbari (University of North Texas, USA), Wenwen Chang (Lanzhou Jiaotong University, China).

## Funding

Funded by The Royal Society (UK) through the International Exchanges 2024 Cost Share Programme (NSFC), award IEC\NSFC\242277, supporting collaborative work between the University of Essex and Lanzhou Jiaotong University.

## Citation and licence

Please cite the article; see [`CITATION.cff`](CITATION.cff). To cite the code itself:

> Sadiq M T, Akbari H, Chang W and Nawaz R 2026 *TS-GC-EWD: trial-stable graph-coherence empirical wavelet decomposition for motor-imagery EEG*, version 1.1.0. Zenodo. https://doi.org/10.5281/zenodo.25753721

The code, documentation and result files are released under the [MIT licence](LICENSE). The EEG recordings are not part of this repository and stay under the terms of their owners. Material of other authors that is marked as such keeps its own licence.

AI tools (Claude, Anthropic; ChatGPT, OpenAI) helped to write and check some analysis scripts, the Python version and this documentation, as stated in the article.
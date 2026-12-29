# 2. Installation

## Python (examples, figures, statistics)

```
python -m venv .venv
.venv\Scripts\activate            # Windows;  source .venv/bin/activate on Linux or macOS
pip install -r requirements.txt
python examples/demo.py
```

To import the package from your own scripts, add the folder `python` to the Python path.

## MATLAB (experiments)

- A recent MATLAB release; the analyses of the revision were run in R2025a.
- Signal Processing Toolbox, and Statistics and Machine Learning Toolbox.
- [BioSig](https://biosig.sourceforge.net) to read the GDF files of BCI Competition IV 2a.
- MEMD and MVMD, only if you want to repeat these two comparisons: see [`matlab/third_party`](../matlab/third_party/README.md).

Test the installation with `run('examples/demo.m')`.

## Tell the scripts where the data are

Set one environment variable to the folder that holds the datasets (its structure is described in [step 3](03_data.md)):

```
setx TSGCEWD_DATA "D:\EEG"        # Windows, then restart MATLAB
export TSGCEWD_DATA=/data/EEG     # Linux or macOS
```
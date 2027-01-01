# 2. Installation

## Python (examples, figures, statistics)

```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
python examples/demo.py
```

On Linux and macOS use `source .venv/bin/activate`. Use `python -m pip` to install into the active environment. Add the checkout’s `python` directory to `PYTHONPATH` to import `tsgcewd` from your own scripts.

## JavaScript

The [browser API](../js/README.md) is shipped in `js/algorithm.js`. Add it to a page with a script tag and use the global `TSGCEWD` object. The causal replay pipeline is in `js/realtime.js`. Run `python tests/test_languages.py --browser` from the root with Edge, Chrome or Chromium installed to compare Python and browser outputs to the MATLAB reference fixtures.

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
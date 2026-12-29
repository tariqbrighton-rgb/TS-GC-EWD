"""Worked example in Python: learn the partition, look at it, decode, and ask which mode the decoder uses.

Run from the repository folder:  python examples/demo.py
"""
import sys
from pathlib import Path
import numpy as np
from scipy.io import loadmat

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "python"))
from tsgcewd import TSGCEWD, ModeCSPClassifier, balanced_accuracy

d = loadmat(here / "demo_data.mat")
X, y, fs = d["X"].astype(float), d["y"].ravel(), float(d["fs"].squeeze())
train, test = np.arange(len(y)) < 100, np.arange(len(y)) >= 100

# 1. learn the partition from training trials only; class labels are not used
m = TSGCEWD(fs).fit(X[train])
print(f"modes K          : {m.n_modes_}")
print(f"centres (Hz)     : {np.round(m.centres_, 2)}")
print(f"boundaries (Hz)  : {np.round(m.boundaries_, 2)}   (the last band is the residual)")
print(f"fallback used    : {m.fallback_}  ({m.source_})")

# 2. check what each mode contains, on test trials
for name, lo, hi in (("mu 8-13 Hz", 8, 13), ("beta 13-30 Hz", 13, 30)):
    print(f"{name:17s}: share of the power in each mode {np.round(m.band_power_share(X[test], lo, hi), 2)}")

# 3. decode with the partition fixed
clf = ModeCSPClassifier().fit(m.transform(X[train]), y[train])
modes = m.transform(X[test])
print(f"balanced accuracy: {100 * balanced_accuracy(y[test], clf.predict(modes)):.1f} % on {test.sum()} test trials")

# 4. ask the decoder which mode it relies on
print(f"mode reliance    : {np.round(clf.reliance(modes, y[test]), 1)} percentage points lost when one mode is shuffled")
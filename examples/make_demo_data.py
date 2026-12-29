"""Writes examples/demo_data.mat: 160 simulated two-class trials with a mu source (10.5 Hz) and a beta source (21 Hz).

No recorded EEG is used. Class 1 weakens the sources on the left side of the head, class 2 on the right side.
"""
from pathlib import Path
import numpy as np
from scipy.io import savemat
from scipy.signal import lfilter

rng = np.random.default_rng(42)
fs, n, R, C = 100, 300, 160, 7                      # Hz, samples (3 s), trials, channels
names = ["FC1", "FC2", "C3", "Cz", "C4", "CP1", "CP2"]
left = np.array([.5, .1, 1, .4, .1, .6, .1])
right = np.array([.1, .5, .1, .4, 1, .1, .6])
t = np.arange(n) / fs
y = np.tile([1, 2], R // 2)
X = np.empty((R, C, n))
for r in range(R):
    noise = lfilter([1], [1, -.9], rng.standard_normal((C, n + 200)), axis=1)[:, 200:]      # background falling with frequency
    X[r] = .55 * noise
    for f0, amp in ((10.5, 1.3), (21.0, .75)):
        for side, weights in ((1, left), (2, right)):
            a = amp * (.72 if y[r] == side else 1.0) * rng.uniform(.75, 1.25)
            X[r] += np.outer(weights, a * np.sin(2 * np.pi * (f0 + rng.normal(0, .25)) * t + rng.uniform(0, 2 * np.pi)))
out = Path(__file__).with_name("demo_data.mat")
savemat(out, dict(X=X.astype("float32"), y=y.astype(float), fs=float(fs), channels=np.array(names, dtype=object)), do_compression=True)
print("written:", out.name, X.shape)
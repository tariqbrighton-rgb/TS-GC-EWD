"""Does a trained decoder keep its decisions in the whole-number arithmetic of a small chip?

usage: python low_precision.py DATA WORKER WORKERS OUT      DATA holds one .mat file per participant (X, y, folds)

A simulation in software, not a test on a chip and not exact to the last bit of one. The bands and the decoder are learned in
double precision on the training folds. The decisions on the test fold are then calculated again with whole numbers of 16, 12,
10, 8 or 6 bits for the samples, the filter coefficients, the filtered signals, the sensor weights, the features and the
decoder weights. Still in floating point: the convolution (by FFT, then rounded to the exact whole number), the rescaling
between the steps, the squares and sums of the variance, the logarithm, the standardisation and the final sum.
Every scale is set from the training trials; larger test values are cut off.
The mode filters are the FIR filters of the live version. First repeat of the five folds, learner version 1.1.
"""
import glob, os, sys
import numpy as np, pandas as pd, scipy.io as sio
from scipy.signal import fftconvolve
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tsgcewd import TSGCEWD, ModeCSPClassifier, balanced_accuracy
from tsgcewd.live import mode_filters

EPS = np.finfo(float).eps
D, w, W, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]


def whole(x, scale, bits):
    """Whole numbers with the given number of bits. Returns the numbers and the size of one step."""
    top = 2 ** (bits - 1) - 1
    step = scale / top
    return np.clip(np.rint(x / step), -top, top), step


def fir(X, h):
    return fftconvolve(X, h[None, None], mode="same", axes=2)


def chip_scores(X, X_train, modes_train, h, clf, bits):
    x, sx = whole(X, np.abs(X_train).max(), bits)
    parts = []
    for hk, M, V in zip(h, modes_train, clf.W_):
        c, sc = whole(hk, np.abs(hk).max(), bits)
        full = np.rint(fir(x, c))                                   # exact sum of whole numbers
        m, sm = whole(full * sx * sc, np.abs(M).max(), bits)
        v, sv = whole(V, np.abs(V).max(), bits)
        p = np.einsum("cj,rcn->rjn", v, m)                          # sum of whole numbers
        s = (p ** 2).sum(2) - p.sum(2) ** 2 / p.shape[2]
        parts.append(np.log(s / (s.sum(1, keepdims=True) + EPS) + EPS))
    z = (np.hstack(parts) - clf.mu_) / clf.sd_
    z, sz = whole(np.where(np.isfinite(z), z, 0)[:, clf.keep_], 8.0, bits)          # features: up to 8 standard deviations
    b = clf.clf_.coef_[0]
    bq, sb = whole(b, np.abs(b).max(), bits)
    return z @ bq * sz * sb + clf.clf_.intercept_[0]


for j, f in enumerate(sorted(glob.glob(D + "/*.mat"))):
    name = os.path.basename(f)[:-4]
    if j % W != w or os.path.exists(f"{out}/{name}.csv"):
        continue
    d = sio.loadmat(f)
    X, y, rows = d["X"].astype(float), d["y"].ravel(), []
    for k in range(1, 6):
        t = d["folds"][:, 0] != k
        m = TSGCEWD(100).fit(X[t])
        h = mode_filters(m.boundaries_, 100, 1.0)
        A, B = ([fir(Z, hk) for hk in h] for Z in (X[t], X[~t]))
        clf = ModeCSPClassifier().fit(A, y[t])
        full = clf.score(B)
        for bits in (64, 16, 12, 10, 8, 6):
            s = full if bits == 64 else chip_scores(X[~t], X[t], A, h, clf, bits)
            rows.append(dict(Dataset=name.split("_")[0], Subject=name.split("_")[1], Fold=k, Modes=m.n_modes_, Taps=h.shape[1], Bits=bits,
                             BA=100 * balanced_accuracy(y[~t], np.where(s > 0, 2, 1)), Same=int(((s > 0) == (full > 0)).sum()), Trials=int((~t).sum())))
    pd.DataFrame(rows).to_csv(f"{out}/{name}.csv", index=False)
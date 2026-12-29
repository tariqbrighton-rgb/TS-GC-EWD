"""Writes the test signals: 12 patterns of known peaks and one two-class recording (seeded, simulated)."""
import numpy as np, scipy.io as sio
from pathlib import Path
from scipy.signal import butter, sosfiltfilt
CASES = [("No rhythm", [], 10, 0), ("One, 10 Hz", [(10, 1)], 10, 0), ("Two equal", [(10, 1), (22, 1)], 10, 0), ("Two unequal, 1 : 0.5", [(10, 1), (22, .5)], 10, 0),
         ("Two unequal, 1 : 0.2", [(10, 1), (22, .2)], 10, 0), ("Two close, 10 and 13 Hz", [(10, 1), (13, 1)], 10, 0), ("Three", [(8, 1), (18, 1), (30, 1)], 10, 0),
         ("Four", [(7, 1), (13, 1), (23, 1), (33, 1)], 10, 0), ("Two, SNR 0 dB", [(10, 1), (22, 1)], 0, 0), ("Two, SNR -5 dB", [(10, 1), (22, 1)], -5, 0),
         ("Two, SNR 30 dB", [(10, 1), (22, 1)], 30, 0), ("Two and a 24-Hz artefact", [(10, 1), (20, 1)], 0, 3)]
sos = butter(4, [4, 40], "band", fs=100, output="sos"); t = np.arange(300) / 100
def make(rng, comps, snr, art, n, gains=None, C=7):
    g = rng.uniform(.5, 1.5, (len(comps), C)) if gains is None else gains; X = np.zeros((n, C, 300))
    for i in range(n):
        clean = np.zeros((C, 300))
        for k, (f, a) in enumerate(comps):
            ph = 2 * np.pi * np.cumsum(f + .3 * np.sin(2 * np.pi * .5 * t + rng.uniform(0, 6.28))) / 100 + rng.uniform(0, 6.28)
            clean += a * (g[i][k] if gains is not None else g[k])[:, None] * (1 + .2 * np.sin(2 * np.pi * .7 * t + rng.uniform(0, 6.28))) * np.cos(ph)
        w = np.fft.irfft(np.fft.rfft(rng.standard_normal((C, 300)), axis=1) * np.r_[0, 1 / np.sqrt(np.fft.rfftfreq(300, .01)[1:])], 300, axis=1); w = sosfiltfilt(sos, w, axis=1)
        X[i] = clean + w * (np.linalg.norm(clean) / np.linalg.norm(w) * 10 ** (-snr / 20) if comps else 1)
        if art: X[i] += art * np.linalg.norm(X[i]) / np.sqrt(C * 300) * np.sqrt(2) * np.array([1, -.8, 1.3, .6, -1.2, .9, -.7])[:C, None] * np.sin(2 * np.pi * 24 * t)
        X[i] /= X[i].std(axis=1, keepdims=True)
    return np.round(X, 4)
if __name__ == "__main__":
    P = np.stack([make(np.random.default_rng(1000), c, s, a, 20) for _, c, s, a in CASES])          # cases x trials x channels x samples
    rng = np.random.default_rng(7); y = np.tile([1, 2], 35); G = [np.array([rng.uniform(.5, 1.5, 7) * np.where(np.arange(7) == (2 if v == 1 else 4), .5, 1), rng.uniform(.5, 1.5, 7), rng.uniform(.5, 1.5, 7), rng.uniform(.5, 1.5, 7)]) for v in y]
    D = make(rng, [(8, 1), (15, 1), (22, 1), (32, 1)], 3, 0, 70, G)
    sio.savemat(Path(__file__).with_name("inputs.mat"), dict(P=P, names=np.array([c[0] for c in CASES], object), D=D, y=y.astype(float), ntrain=np.array([20., 40.])), do_compression=True); print(P.shape, D.shape)
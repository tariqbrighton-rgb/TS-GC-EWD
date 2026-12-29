"""TS-GC-EWD on a live stream: causal filters only, one decision every 0.1 s.

The published method filters whole trials forwards and backwards. That needs samples from the future.
Here every filter uses past samples only, and the calibration recording is filtered in the same way.

    dec = LiveDecoder(fs).calibrate(recording, cues, labels)     # channels x samples, cue samples, two classes
    for chunk in stream: for t, score in dec.push(chunk): ...    # score > 0 means the second class
"""
import numpy as np
from scipy.signal import butter, lfilter, sosfilt
from .model import TSGCEWD, ModeCSPClassifier, filter_bank


def mode_filters(boundaries, fs, seconds):
    """One linear-phase FIR filter per signal mode, with the gains of the TS-GC-EWD filter bank."""
    n = int(round(seconds * fs)) // 2 * 2 + 1
    N = 8 * n
    f = np.arange(N) * fs / N
    H = filter_bank(np.minimum(f, fs - f), boundaries, fs)[:-1]
    h = np.real(np.fft.ifft(H, axis=1))
    return np.roll(h, n // 2, axis=1)[:, :n] * np.hamming(n)


class LiveDecoder:
    def __init__(self, fs, window=(0.5, 3.5), filter_seconds=1.0, step=0.1, max_modes=10, scaling="relative"):
        self.fs, self.window, self.filter_seconds, self.max_modes = float(fs), window, filter_seconds, max_modes
        self.scaling = scaling
        self.step = int(round(step * fs))
        self.sos = butter(2, [4, 40], "bandpass", fs=fs, output="sos")
        self.n = int(round((window[1] - window[0]) * fs))
        self.a = int(round(window[0] * fs))

    @property
    def delay(self):
        """Delay of the mode filters in samples."""
        return self.h.shape[1] // 2

    def calibrate(self, x, cues, y, subsets=10, seed=0):
        x = np.asarray(x, float)
        self.x0 = x[:, :1].copy()                       # the first sample removes the offset of the amplifier
        z = sosfilt(self.sos, x - self.x0, axis=1)
        cut = lambda s, d: np.array([s[:, c + self.a + d:c + self.a + d + self.n] for c in cues])
        y = np.asarray(y)
        E = cut(z, 0)
        E = E - E.mean(2, keepdims=True)
        self.model = TSGCEWD(self.fs, self.max_modes, self.scaling).fit(E)
        rng = np.random.default_rng(seed)
        self.fallbacks = sum(TSGCEWD(self.fs, self.max_modes, self.scaling).fit(E[rng.permutation(len(E))[:round(.8 * len(E))]]).fallback_ for _ in range(subsets))
        self.h = mode_filters(self.model.boundaries_, self.fs, self.filter_seconds)
        M = [cut(lfilter(h, 1, z, axis=1), self.delay) for h in self.h]
        self.clf = ModeCSPClassifier().fit(M, y)
        self.classes = self.clf.clf_.classes_
        return self.reset()

    def reset(self, first=None):
        C = len(self.x0)
        if first is not None:
            self.x0 = np.asarray(first, float).reshape(-1, 1)
        self.s1 = np.zeros((len(self.sos), C, 2))
        self.tail = np.zeros((C, self.h.shape[1] - 1))
        self.buf = np.zeros((len(self.h), C, self.n))
        self.t = 0
        return self

    def push(self, chunk):
        """Take channels x samples of any length. Returns [(sample number, score), ...]."""
        out, i, chunk = [], 0, np.asarray(chunk, float)
        while i < chunk.shape[1]:
            m = min(self.step - self.t % self.step, chunk.shape[1] - i)
            z, self.s1 = sosfilt(self.sos, chunk[:, i:i + m] - self.x0, axis=1, zi=self.s1)
            w = np.concatenate([self.tail, z], 1)
            self.tail = w[:, w.shape[1] - self.tail.shape[1]:]
            W = np.lib.stride_tricks.sliding_window_view(w, self.h.shape[1], axis=1)
            new = np.einsum("cmk,jk->jcm", W, self.h[:, ::-1])
            self.buf = np.concatenate([self.buf[:, :, m:], new], 2)
            self.t += m
            i += m
            if self.t % self.step == 0:
                out.append((self.t, self.score(self.buf)))
        return out

    def score(self, modes):
        return float(self.clf.score([M[None] for M in modes])[0])
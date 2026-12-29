"""Evidence, filter bank and decoder. Arrays are trials x channels x samples."""
from dataclasses import dataclass, field
import numpy as np
from scipy.linalg import eigh
from .learner import learn, cons, n01, sm, EPS

RESIDUAL_HZ = 40.0   # upper edge of the last signal mode
TAU_HZ = 1.5         # half-width of the transition between two filters


def check_signals(X, fs):
    """Stops with a clear message when a partition cannot be learned from these signals."""
    if X.ndim != 3:
        raise ValueError("The signals must be an array of trials x channels x samples.")
    if not np.isfinite(X).all():
        raise ValueError("The signals contain missing values. Remove these trials first.")
    if not np.isfinite(fs) or fs < 2 * RESIDUAL_HZ + 0.5:
        raise ValueError("The sampling rate must be at least 80.5 Hz, because the last signal mode ends at 40 Hz.")
    if len(X) < 2:
        raise ValueError("At least two trials are needed to measure the trial stability.")
    if not np.ptp(X, axis=2).any():
        raise ValueError("The signals are constant, so there is no spectrum to learn from.")


def evidence(X, fs, band=(4.0, 40.0)):
    """Normalised power, cross-spectral concentration and trial stability of the training trials."""
    X = np.asarray(X, float)
    check_signals(X, fs)
    R, C, N = X.shape
    nfft = max(512, 2 ** int(np.ceil(np.log2(N))))
    f = np.arange(nfft // 2 + 1) * fs / nfft
    keep = (f >= band[0]) & (f <= band[1])
    F = np.fft.fft(X, nfft, axis=2)[:, :, : nfft // 2 + 1][:, :, keep]
    P = np.abs(F) ** 2
    P = P / (P.sum(2, keepdims=True) + EPS)
    power = P.sum((0, 1)) / (R * C + EPS)
    trial = P.mean(1)
    S = np.einsum("rcf,rdf->fcd", F.conj(), F) / max(R, 1)
    trace = np.real(np.einsum("fcc->f", S))
    top = np.linalg.eigvalsh((S + S.conj().transpose(0, 2, 1)) / 2)[:, -1]
    kappa = np.where(trace > EPS, top / (trace + EPS), 0.0)
    stab = 1 / (1 + trial.std(0, ddof=1) / (trial.mean(0) + EPS))
    p, c, s = (n01(sm(v, 3)) for v in (power, kappa, stab))
    return f[keep], p, c, s, cons(p, c, s)


def filter_bank(freq, boundaries, fs, tau=TAU_HZ):
    """Smooth filters whose squared gains add up to one at every frequency."""
    freq = np.asarray(freq, float)

    def rise(c):
        return np.where(freq >= c + tau, 1.0, np.where(freq <= c - tau, 0.0, 0.5 - 0.5 * np.cos(np.pi * (freq - c + tau) / (2 * tau))))

    b = np.asarray(boundaries, float)
    K = len(b) - 1
    U = np.array([(1.0 if k == 0 else rise(b[k])) * (1.0 if k == K - 1 else 1 - rise(b[k + 1])) * np.ones_like(freq) for k in range(K)])
    H = U / np.sqrt((U ** 2).sum(0) + EPS)
    H[:, (freq < 0) | (freq > fs / 2)] = 0
    return H


def decompose(X, fs, boundaries):
    """Apply the shared filter bank. Returns modes x trials x channels x samples; the last mode is the residual."""
    X = np.asarray(X, float)
    N = X.shape[2]
    f = np.arange(N) * fs / N
    H = filter_bank(np.minimum(f, fs - f), boundaries, fs)
    F = np.fft.fft(X, axis=2)
    return np.array([np.real(np.fft.ifft(F * h, axis=2)) for h in H])


@dataclass
class TSGCEWD:
    """Learn one spectral partition from training trials and apply it, unchanged, to any trial.

    max_modes=10 gives the automatic mode count (Auto-K); max_modes=2 the two-mode version.
    scaling='relative' is version 1.1; scaling='minmax' gives the partitions of the paper (version 1.0).
    """
    fs: float
    max_modes: int = 10
    scaling: str = "relative"
    centres_: np.ndarray = field(default=None, repr=False)
    boundaries_: np.ndarray = field(default=None, repr=False)
    fallback_: bool = None
    source_: str = None

    def fit(self, X):
        f, p, c, s, q = evidence(X, self.fs)
        pk, inner, fb, src, nd, na = learn(f, q, p, c, s, maxK=self.max_modes, scaling=self.scaling)
        b = np.array([0.0, *inner, RESIDUAL_HZ, self.fs / 2])
        for i in range(1, len(b)):
            if b[i] <= b[i - 1] + 0.25:
                b[i] = b[i - 1] + 0.25
        self.centres_, self.boundaries_, self.fallback_, self.source_ = np.asarray(pk), b, bool(fb), src
        self.evidence_ = dict(f=f, power=p, concentration=c, stability=s, consensus=q)
        return self

    @property
    def n_modes_(self):
        return len(self.centres_)

    def transform(self, X):
        """Signal modes only (the residual band above 40 Hz is left out)."""
        return decompose(X, self.fs, self.boundaries_)[: self.n_modes_]

    def band_power_share(self, X, lo, hi):
        """Share of the original power between lo and hi (Hz) that each signal mode contains."""
        f = np.fft.rfftfreq(np.shape(X)[2], 1 / self.fs)
        k = (f >= lo) & (f <= hi)
        pw = lambda Z: (np.abs(np.fft.rfft(Z, axis=2)) ** 2)[:, :, k].sum()
        return np.array([pw(M) for M in self.transform(X)]) / pw(np.asarray(X, float))


def _cov(X):
    C = np.einsum("rcn,rdn->rcd", X, X)
    return (C / (np.einsum("rcc->r", C)[:, None, None] + EPS)).mean(0)


def _csp(X, y, pairs, reg):
    n = X.shape[1]
    a, b = np.unique(y)
    I = reg * np.eye(n) / n
    C1, C2 = ((1 - reg) * _cov(X[y == k]) + I for k in (a, b))
    w, V = eigh(C1, C1 + C2 + I)
    V = V[:, np.argsort(-w)]
    pairs = min(pairs, n // 2)
    return np.hstack([V[:, :pairs], V[:, -pairs:]])


def _logvar(X, W):
    v = np.einsum("cj,rcn->rjn", W, X).var(2, ddof=1)
    return np.log(v / (v.sum(1, keepdims=True) + EPS) + EPS)


def _rank(F, y, most):
    """Columns with the largest class difference (Welch t), as rankFeaturesTstat.m. At most half the number of trials."""
    a, b = (F[y == k] for k in np.unique(y))
    t = np.abs(a.mean(0) - b.mean(0)) / np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b) + EPS)
    return np.argsort(-t, kind="stable")[: min(most, F.shape[1], max(1, len(y) // 2))]


class ModeCSPClassifier:
    """Common spatial patterns in each mode, log-variance features, ridge logistic regression.

    At most max_features features, and never more than half the number of training trials, are used (as in MATLAB).
    Features that are constant or not finite in the training trials are left out, as in MATLAB. A test value that is
    not finite is replaced by the training mean.
    The regression is solved to a tight tolerance; a loose one changed single trials close to the decision limit.
    """

    def __init__(self, pairs=2, reg=1e-3, ridge=1e-3, max_features=50):
        self.pairs, self.reg, self.ridge, self.max_features = pairs, reg, ridge, max_features

    def fit(self, modes, y):
        from sklearn.linear_model import LogisticRegression
        y = np.asarray(y)
        if len(np.unique(y)) != 2:
            raise ValueError("Exactly two classes are needed.")
        self.W_ = [_csp(M, y, self.pairs, self.reg) for M in modes]
        F = self._features(modes)
        use = np.isfinite(F).all(0)
        use[use] = F[:, use].std(0, ddof=1) > 1e-10          # decided from the training trials only
        if not use.any():
            raise ValueError("No feature varies between the training trials.")
        self.mu_, self.sd_ = np.zeros(F.shape[1]), np.ones(F.shape[1])
        self.mu_[use], self.sd_[use] = F[:, use].mean(0), F[:, use].std(0, ddof=1)
        Z, columns = (F - self.mu_) / self.sd_, np.flatnonzero(use)
        self.keep_ = np.sort(columns[_rank(Z[:, columns], y, self.max_features)])
        self.clf_ = LogisticRegression(C=1 / (self.ridge * len(y)), max_iter=100000, tol=1e-10).fit(Z[:, self.keep_], y)
        return self

    def _features(self, modes):
        return np.hstack([_logvar(M, W) for M, W in zip(modes, self.W_)])

    def predict(self, modes):
        return self.clf_.predict(self.standardise(modes)[:, self.keep_])

    def standardise(self, modes):
        """All features, scaled with the training mean and standard deviation."""
        Z = (self._features(modes) - self.mu_) / self.sd_
        return np.where(np.isfinite(Z), Z, 0.0)

    def score(self, modes):
        """Positive values mean the second class."""
        return self.clf_.decision_function(self.standardise(modes)[:, self.keep_])

    def reliance(self, modes, y, repeats=32, seed=0):
        """Loss of balanced accuracy (percentage points) when the features of one mode are shuffled between trials."""
        rng = np.random.default_rng(seed)
        F = self.standardise(modes)
        base = balanced_accuracy(y, self.clf_.predict(F[:, self.keep_]))
        out, a = [], 0
        for W in self.W_:
            idx, d = np.arange(a, a + W.shape[1]), []
            a += W.shape[1]
            for _ in range(repeats):
                G = F.copy()
                G[:, idx] = F[rng.permutation(len(F))][:, idx]
                d.append(base - balanced_accuracy(y, self.clf_.predict(G[:, self.keep_])))
            out.append(100 * np.mean(d))
        return np.array(out)


def balanced_accuracy(y, yh):
    y, yh = np.asarray(y), np.asarray(yh)
    return float(np.mean([(yh[y == k] == k).mean() for k in np.unique(y)]))
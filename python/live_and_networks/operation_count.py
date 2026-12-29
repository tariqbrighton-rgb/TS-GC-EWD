"""How much work and memory does one trained live decoder need?

usage: python operation_count.py OUT.csv            the tables
       python operation_count.py OUT.csv --check    also counts the operations of the real program, one by one

Two designs are kept apart:
  program   live.py as it is. For every answer it applies the sensor weights to the whole window of three seconds again.
  streaming a design that has not been built. It applies the sensor weights once to each new sample, stores the weighted
            samples and keeps running sums for the variance.
Numbers for a chip (delay, power, logic, memory blocks) cannot be calculated here. They have not been measured.
"""
import csv, sys, os
import numpy as np

C, FS, TAPS, N, RATE, J, SECTIONS = 7, 100, 101, 300, 10, 4, 2
# sensors, samples per second, filter values per mode, samples per window, answers per second, weighted signals per mode,
# second-order sections of the 4-40 Hz filter (five multiplications each: b0, b1, b2, a1, a2)


def work(K, design):
    """Operations per second with K modes."""
    F = J * K                                               # features
    m = {"band-pass filter": 5 * SECTIONS * C * FS, "mode filters": TAPS * C * FS * K}
    if design == "program":
        m["sensor weights"] = C * J * N * RATE * K
        m["squares for the variance"] = N * F * RATE
    else:
        m["sensor weights"] = C * J * FS * K
        m["squares for the variance"] = 2 * F * FS + F * RATE   # the new and the oldest sample, and the square of the sum
    m["decoder weights"] = F * RATE
    divisions = (2 + 1 + 1) * F * RATE                      # mean, variance, share of the mode, standardisation
    return m, divisions, F * RATE                           # multiplications, divisions, logarithms


def memory(K, design):
    """Stored numbers with K modes."""
    F = J * K
    s = {"start value of each sensor": C, "band-pass filter, values": 6 * SECTIONS, "band-pass filter, states": 2 * SECTIONS * C,
         "input of the mode filters": (TAPS - 1) * C, "mode filters, values": TAPS * K, "sensor weights": C * J * K,
         "mean, spread and weight of each feature": 3 * F, "decoder constant": 1}
    if design == "program":
        s["filtered signals, whole window"] = C * N * K
    else:
        s["weighted signals, whole window"] = J * N * K
        s["running sums"] = 2 * F
    return s


def rows():
    for design in ("program", "streaming"):
        for K in (2, 9):
            m, d, l = work(K, design)
            for k, v in m.items():
                yield design, K, "multiplications per second", k, v
            yield design, K, "multiplications per second", "TOTAL", sum(m.values())
            yield design, K, "divisions per second", "TOTAL", d
            yield design, K, "logarithms per second", "TOTAL", l
            s = memory(K, design)
            for k, v in s.items():
                yield design, K, "stored numbers", k, v
            yield design, K, "stored numbers", "TOTAL", sum(s.values())
            yield design, K, "bytes with 16 bits per number", "TOTAL", 2 * sum(s.values())


class Counted:
    """A number that counts its own multiplications and divisions."""
    n = dict(mul=0, div=0, log=0)
    __slots__ = ("v",)

    def __init__(self, v): self.v = float(v)
    def _f(o): return o.v if isinstance(o, Counted) else float(o)
    def __add__(a, b): return Counted(a.v + Counted._f(b))
    __radd__ = __add__
    def __sub__(a, b): return Counted(a.v - Counted._f(b))
    def __rsub__(a, b): return Counted(Counted._f(b) - a.v)
    def __neg__(a): return Counted(-a.v)
    def __mul__(a, b): Counted.n["mul"] += 1; return Counted(a.v * Counted._f(b))
    __rmul__ = __mul__
    def __truediv__(a, b): Counted.n["div"] += 1; return Counted(a.v / Counted._f(b))
    def __float__(a): return a.v
    def log(a): Counted.n["log"] += 1; return Counted(np.log(a.v))
    def conjugate(a): return a


def check():
    """Runs live.py on simulated signals, then repeats its last second with numbers that count, and compares both."""
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from scipy.signal import sosfilt
    from tsgcewd.live import LiveDecoder
    g = np.random.default_rng(1)
    t = np.arange(60 * 5 * FS) / FS
    y = g.integers(0, 2, 58)
    x = g.normal(0, 1, (C, len(t)))
    cues = np.arange(58) * 5 * FS + 100
    for c, k in zip(cues, y):
        s = slice(c, c + 400)
        x[k, s] += 3 * np.sin(2 * np.pi * 10 * t[s]); x[5 + k, s] += 2 * np.sin(2 * np.pi * 21 * t[s])
    d = LiveDecoder(FS, max_modes=2).calibrate(x, cues, y)
    K = len(d.h)
    d.push(x[:, :1000])
    state = (d.s1.copy(), d.tail.copy(), d.buf.copy())
    want = d.push(x[:, 1000:1100])
    O = np.vectorize(Counted, otypes=[object])
    s1, tail, buf = state
    got, z0 = [], x[:, 1000:1100] - d.x0
    for u in range(RATE):
        part = z0[:, 10 * u:10 * u + 10]
        z = np.empty(part.shape, object)                    # band-pass filter, direct form II transposed
        for c in range(C):
            for i in range(10):
                v = Counted(part[c, i])
                for q in range(len(d.sos)):
                    b0, b1, b2, _, a1, a2 = d.sos[q]
                    r = v * b0 + s1[q, c, 0]
                    s1o = v * b1 - r * a1 + s1[q, c, 1]
                    s2o = v * b2 - r * a2
                    s1[q, c, 0], s1[q, c, 1] = s1o.v, s2o.v
                    v = r
                z[c, i] = v
        w = np.concatenate([tail, z.astype(float)], 1); tail = w[:, 10:]
        W = np.lib.stride_tricks.sliding_window_view(w, TAPS, axis=1)
        new = np.array([(O(W) * h[::-1]).sum(-1) for h in d.h])
        buf = np.concatenate([buf[:, :, 10:], new.astype(float)], 2)
        F = []
        for M, V in zip(buf, d.clf.W_):
            p = [sum(O(M[c]) * V[c, j] for c in range(C)) for j in range(J)]
            v = []
            for q in p:
                mean = q.sum() / N; e = q - mean
                v.append((e * e).sum() / (N - 1))
            tot = sum(v)
            F += [(a / (tot + 2.2e-16) + 2.2e-16).log() for a in v]
        Z = [(f - a) / b for f, a, b in zip(F, d.clf.mu_, d.clf.sd_)]
        got.append(float(sum(Z[i] * b for i, b in zip(d.clf.keep_, d.clf.clf_.coef_[0])) + d.clf.clf_.intercept_[0]))
    m, di, lo = work(K, "program")
    err = max(abs(a - b[1]) for a, b in zip(got, want))
    print(f"modes {K}; largest difference from live.py in ten answers {err:.1e}")
    print(f"multiplications counted {Counted.n['mul']:,}, calculated {sum(m.values()):,}")
    print(f"divisions counted {Counted.n['div']:,}, calculated {di:,}; logarithms {Counted.n['log']}, calculated {lo}")
    held = d.x0.size + d.sos.size + d.s1.size + d.tail.size + d.h.size + d.buf.size + sum(V.size for V in d.clf.W_) \
        + d.clf.mu_.size + d.clf.sd_.size + d.clf.clf_.coef_.size + 1
    print(f"numbers held by live.py {held:,}, calculated {sum(memory(K, 'program').values()):,}")
    ok = err < 1e-8 and Counted.n["mul"] == sum(m.values()) and Counted.n["div"] == di and Counted.n["log"] == lo and held == sum(memory(K, "program").values())
    print("CHECK PASSED" if ok else "CHECK FAILED")
    return ok


if __name__ == "__main__":
    R = list(rows())
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.writer(f); w.writerow(["Design", "Modes", "Quantity", "Part", "Value"]); w.writerows(R)
    for r in R:
        if r[3] == "TOTAL": print(*r)
    if "--check" in sys.argv: sys.exit(0 if check() else 1)
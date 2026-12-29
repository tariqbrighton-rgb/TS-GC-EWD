"""How a constant offset becomes a 24-Hz line when a recording is resampled from 1000 to 512 Hz.

Simulated signal, no recorded EEG. Run:  python examples/demo_resampling_artefact.py
"""
import numpy as np
from scipy.signal import firwin, upfirdn, welch


def resample_1000_to_512(x, p=64, q=125, n=10, beta=5):
    """The default design of MATLAB resample(x, 64, 125)."""
    h = firwin(2 * n * max(p, q) + 1, 1 / max(p, q), window=("kaiser", beta), scale=False)
    y = upfirdn(p * h / h.sum(), x, p, q)
    return y[int(np.ceil(n * max(p, q) / q)):]


rng = np.random.default_rng(0)
x = np.cumsum(rng.standard_normal(60000)); x = 5 * (x - np.convolve(x, np.ones(500) / 500, "same"))
x = 10 * x / x.std()                                  # 60 s of background activity, 10 uV
offset = 20000.0                                      # constant offset of a DC-coupled amplifier, uV
for name, y in (("resampled first, offset removed later", resample_1000_to_512(x + offset)),
                ("offset removed first, then resampled", resample_1000_to_512(x + offset - np.mean(x + offset)))):
    y = y[512:-512] - y[512:-512].mean()
    f, P = welch(y, 512, nperseg=2048)
    line = P[np.argmin(abs(f - 24))]
    near = P[(abs(f - 24) > 1) & (abs(f - 24) < 3)].mean()
    print(f"{name:40s}: power at 24 Hz is {10 * np.log10(line / near):5.1f} dB above its neighbours")
print("expected frequency: |1000 - 2 x 512| =", abs(1000 - 2 * 512), "Hz")
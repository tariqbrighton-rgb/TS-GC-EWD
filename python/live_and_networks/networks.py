"""EEGNet and ShallowConvNet on the benchmark signals and folds (protocol, part A2).

usage: python networks.py DATA OUT WORKER WORKERS REPEATS [200]      e.g. python networks.py data out 0 1 1
With 200, each network is trained for 200 epochs on all training trials, without early stopping.

DATA holds one MAT file for each participant, written by export_benchmark.m: X (trials x 7 x 300), y (1, 2), folds (trials x 10).
Needs torch and braindecode 2.1.0.
"""
import glob, os, sys, time, warnings
import numpy as np, pandas as pd, scipy.io as sio, torch
warnings.filterwarnings("ignore")
from braindecode.models import EEGNet, ShallowFBCSPNet

torch.set_num_threads(1)
DATA, OUT, w, W, reps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), [int(r) for r in sys.argv[5].split(",")]
FULL = "200" in sys.argv[6:]


class Win(torch.nn.Module):
    """The first convolution of EEGNet, computed as a matrix product. Same output and gradients, about twice as fast on a CPU."""
    def __init__(s, c):
        super().__init__(); s.weight = c.weight
    def forward(s, x):
        n, _, C, T = x.shape
        w = torch.nn.functional.pad(x.reshape(n, C, T), (25, 25)).unfold(2, 50, 1)
        return (w @ s.weight.reshape(-1, 50).T).permute(0, 3, 1, 2)


def make(net):
    if net == "shallow":
        return ShallowFBCSPNet(n_chans=7, n_outputs=2, n_times=300, sfreq=100, filter_time_length=10, pool_time_length=30, pool_time_stride=6, final_conv_length="auto")
    m = EEGNet(n_chans=7, n_outputs=2, n_times=300, sfreq=100, kernel_length=50, depthwise_kernel_length=16, drop_prob=.5)
    m.conv_temporal = Win(m.conv_temporal)
    return m


def train(X, y, net, seed):
    rng = np.random.default_rng(seed); torch.manual_seed(seed)
    va = np.concatenate([rng.permutation(np.where(y == k)[0])[:max(1, round(.2 * (y == k).sum()))] for k in (0, 1)])
    tr = np.arange(len(y)) if FULL else np.setdiff1d(np.arange(len(y)), va)
    sd = X[tr].std((0, 2), keepdims=True) + 1e-12
    T = lambda i: torch.tensor(X[i] / sd, dtype=torch.float32)
    Xt, Xv, yt, yv, ce = T(tr), T(va), torch.tensor(y[tr]), torch.tensor(y[va]), torch.nn.functional.cross_entropy
    m = make(net); m(Xt[:2]); o = torch.optim.Adam(m.parameters(), 1e-3); best, bad = 9e9, 0
    for e in range(200):
        m.train(); p = rng.permutation(len(tr))
        for b in np.array_split(p, max(1, round(len(p) / 32))):
            o.zero_grad(); ce(m(Xt[b]), yt[b]).backward(); o.step()
        m.eval()
        with torch.no_grad(): v = ce(m(Xv), yv).item()
        if v < best - 1e-6: best, bad, ep, keep = v, 0, e + 1, {k: q.clone() for k, q in m.state_dict().items()}
        else:
            bad += 1
            if bad >= 40 and not FULL: break
    if FULL: ep = 200
    else: m.load_state_dict(keep)
    m.eval()
    return m, sd, ep, e + 1


jobs = [(r, f, n) for r in reps for f in sorted(glob.glob(DATA + "/*.mat")) for n in ("shallow", "eegnet")]
for j, (r, f, net) in enumerate(jobs):
    s = os.path.basename(f)[:-4]; out = f"{OUT}/{net}_{s}_r{r}.csv"
    if j % W != w or os.path.exists(out): continue
    d = sio.loadmat(f); X = d["X"].astype(np.float32); y = d["y"].ravel().astype(int) - 1; F = d["folds"][:, r - 1]; R = []
    for k in range(1, 6):
        t = time.time(); tr, te = F != k, F == k; m, sd, ep, ne = train(X[tr], y[tr], net, 1000 * r + k)
        with torch.no_grad(): h = m(torch.tensor(X[te] / sd, dtype=torch.float32)).argmax(1).numpy()
        ba = 100 * np.mean([(h[y[te] == c] == c).mean() for c in (0, 1)])
        R.append(dict(Dataset=s.split("_")[0], Subject=s.split("_")[1], Method=net, Repeat=r, Fold=k, NTrain=int(tr.sum()), NTest=int(te.sum()), BA=ba, BestEpoch=ep, Epochs=ne, Seconds=time.time() - t))
    pd.DataFrame(R).to_csv(out, index=False)
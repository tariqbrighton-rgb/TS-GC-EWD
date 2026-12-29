"""Replay of recordings through the live decoder, in time order (protocol, part B).

usage: python replay.py DATASET WORKER WORKERS OUT      DATASET is iv2a or physionet
TSGCEWD_DATA is the folder with IV2a_Data. PHYSIONET is the folder "files" of the EEG Motor Movement/Imagery Dataset. Needs mne.
The learner is version 1.1. Set TSGCEWD_SCALING=minmax for version 1.0.
"""
import sys, glob, os, time, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
ds, w, W, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mne; mne.set_log_level("ERROR"); from tsgcewd import *; from tsgcewd.live import LiveDecoder; from scipy.signal import butter, sosfiltfilt; import scipy.io as sio
C7 = ['FC1', 'FC2', 'C3', 'CZ', 'C4', 'CP1', 'CP2']; RULE = os.environ.get('TSGCEWD_SCALING', 'relative'); BOX = os.environ.get('TSGCEWD_DATA', ''); PH = os.environ.get('PHYSIONET', '')
IV = ['Fz','FC3','FC1','FCz','FC2','FC4','C5','C3','C1','Cz','C2','C4','C6','CP3','CP1','CPz','CP2','CP4','P1','Pz','P2','POz']
def hold(x):
    x = x.copy()
    for c in range(len(x)):
        b = ~np.isfinite(x[c]); i = np.where(~b, np.arange(x.shape[1]), 0); np.maximum.accumulate(i, out=i); x[c] = x[c][i]; x[c][~np.isfinite(x[c])] = 0
    return x
def iv2a(s, ses):
    r = mne.io.read_raw_gdf(f"{BOX}/IV2a_Data/EEG_BCI_IV_2a/{s}{ses}.gdf"); X = r.get_data()[[[q.upper() for q in IV].index(c) for c in C7]] * 1e6; fs = r.info['sfreq']; a = r.annotations; t = np.round(a.onset * fs).astype(int); d = a.description
    cue = t[np.isin(d, ['769', '770', '771', '772'] if ses == 'T' else ['783'])]; start = t[d == '768']; rej = t[d == '1023']
    y = (np.array([int(q) for q in d[np.isin(d, ['769', '770', '771', '772'])]]) - 768) if ses == 'T' else sio.loadmat(f"{BOX}/IV2a_Data/true_labels/{s}E.mat")['classlabel'].ravel()
    bad = np.array([any((c - 2.6 * fs < q) & (q < c + .1 * fs) for q in rej) for c in cue]); fin = np.array([np.isfinite(X[:, c:c + int(4.2 * fs)]).all() for c in cue]); k = (y <= 2) & ~bad & fin; return hold(X), fs, cue[k], y[k]
def phys(s, runs):
    L, cu, Y, o = [], [], [], 0
    for r in runs:
        q = mne.io.read_raw_edf(f"{PH}/{s}/{s}R{r:02d}.edf"); n = [c.upper().strip('.') for c in q.ch_names]; X = q.get_data()[[n.index(c) for c in C7]] * 1e6; fs = q.info['sfreq']; a = q.annotations; t = np.round(a.onset * fs).astype(int)
        k = np.isin(a.description, ['T1', 'T2']) & (t + int(4.1 * fs) < X.shape[1]); L.append(X - X[:, :1]); cu += list(t[k] + o); Y += [1 if v == 'T1' else 2 for v in a.description[k]]; o += X.shape[1]
    return np.concatenate(L, 1), fs, np.array(cu), np.array(Y)
S = [f"A{i:02d}" for i in range(1, 10)] if ds == 'iv2a' else [f"S{i:03d}" for i in range(1, 110)]
for j, s in enumerate(S):
    f = f"{out}/{ds}_{s}"
    if j % W != w or os.path.exists(f + '.csv'): continue
    try: tr, te = (iv2a(s, 'T'), iv2a(s, 'E')) if ds == 'iv2a' else (phys(s, [4, 8]), phys(s, [12]))
    except Exception as e: print(s, 'left out', repr(e)[:120]); continue
    X, fs, c, y = tr; Z, f2, d, v = te
    if fs != f2: print(s, 'left out: rates differ', fs, f2); continue
    sos = butter(4, [4, 40], 'bandpass', fs=fs, output='sos'); n0, N = int(.5 * fs), int(3 * fs); ep = lambda x, q: np.array([x[:, i + n0:i + n0 + N] for i in q]); R = []
    A, B = ep(sosfiltfilt(sos, X, axis=1), c), ep(sosfiltfilt(sos, Z, axis=1), d); A -= A.mean(2, keepdims=True); B -= B.mean(2, keepdims=True); m = TSGCEWD(fs, scaling=RULE).fit(A); q = ModeCSPClassifier().fit(m.transform(A), y); R.append(dict(version='offline', ba=100 * balanced_accuracy(v, q.predict(m.transform(B))), K=m.n_modes_, delay=np.nan))
    curves = []
    for sec in (1.0, .75, .5):
        L = LiveDecoder(fs, filter_seconds=sec, scaling=RULE).calibrate(X, c, y); L.reset(Z[:, 0]); h = L.step; T = []; t, sc = [], []
        for i in range(0, Z.shape[1] - h + 1, h):
            q0 = time.perf_counter(); o = L.push(Z[:, i:i + h]); T.append(time.perf_counter() - q0); t += [a for a, _ in o]; sc += [b for _, b in o]
        t, sc = np.array(t), np.array(sc); at = lambda sec_: sc[np.minimum(np.searchsorted(t, d + sec_ * fs), len(sc) - 1)]; end = 3.5 + L.delay / fs; hh = np.where(at(end) > 0, L.classes[1], L.classes[0]); T = np.array(T) * 1000
        R.append(dict(version=f'live {sec}', ba=100 * balanced_accuracy(v, hh), K=L.model.n_modes_, delay=L.delay / fs, fallback=L.fallbacks, ms_median=np.median(T), ms_99=np.percentile(T, 99), ms_max=T.max(), updates=len(T)))
        if sec == 1: curves = [dict(ds=ds, s=s, time=g, ba=100 * balanced_accuracy(v, np.where(at(g) > 0, L.classes[1], L.classes[0]))) for g in np.arange(0, 4.55 if ds == 'iv2a' else 4.05, .1)]
    pd.DataFrame(R).assign(ds=ds, s=s, fs=fs, ntrain=len(y), ntest=len(v)).to_csv(f + '.csv', index=False); pd.DataFrame(curves).to_csv(f + '_curve.txt', index=False); print(s, fs, len(y), len(v), [round(r['ba'], 1) for r in R], flush=True)
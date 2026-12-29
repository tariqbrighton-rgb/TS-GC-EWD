"""Time to learn from one person: the same training fold, one processor thread, one method after the other.

usage: python learning_time.py DATA OUT.csv      Needs torch and braindecode (see networks.py).
"""
import ctypes, os, sys, time, types
import numpy as np, pandas as pd, scipy.io as sio
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
DATA, OUT = sys.argv[1:3]
sys.argv = ["networks.py", os.path.join(HERE, "none"), OUT, "0", "1", "1", "200"]      # full training; the folder does not exist, so no job runs
net = types.ModuleType("net"); exec(compile(open(os.path.join(HERE, "networks.py"), encoding="utf-8").read(), "networks.py", "exec"), net.__dict__)
from tsgcewd import TSGCEWD, ModeCSPClassifier

if os.name == "nt":      # Windows slows programs without a window; ask it not to, for the whole measurement
    class Throttle(ctypes.Structure): _fields_ = [("version", ctypes.c_ulong), ("control", ctypes.c_ulong), ("state", ctypes.c_ulong)]
    k32 = ctypes.WinDLL("kernel32"); k32.GetCurrentProcess.restype = ctypes.c_void_p; k32.SetProcessInformation.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
    q = Throttle(1, 1, 0); print("full speed:", k32.SetProcessInformation(k32.GetCurrentProcess(), 4, ctypes.byref(q), ctypes.sizeof(q)), flush=True)
R = []
for s in ("Chinese_S213", "IV2a_A05", "IVa_aa", "Netherlands_20"):
    d = sio.loadmat(f"{DATA}/{s}.mat"); X = d["X"]; y = d["y"].ravel().astype(int); k = d["folds"][:, 0] != 1; A = X[k].astype(float); T = []
    for _ in range(5):
        t = time.perf_counter(); m = TSGCEWD(100, scaling='minmax').fit(A); ModeCSPClassifier().fit(m.transform(A), y[k]); T.append(time.perf_counter() - t)
    r = dict(Participant=s, Trials=int(k.sum()), TSGCEWD=float(np.median(T)))
    for n in ("eegnet", "shallow"):
        t = time.perf_counter(); net.train(X[k].astype(np.float32), y[k] - 1, n, 1001); r[n] = time.perf_counter() - t
    R.append(r); print(r, flush=True)
pd.DataFrame(R).round(4).to_csv(OUT, index=False)
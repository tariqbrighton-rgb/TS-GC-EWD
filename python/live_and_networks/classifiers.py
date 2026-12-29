"""Six classifiers on the TS-GC-EWD features, next to the logistic regression of the paper (protocol, part A1). Version 1.0 of the learner, as in the article.

usage: python classifiers.py DATA OUT WORKER WORKERS
"""
import sys, os, glob, warnings, numpy as np, scipy.io as sio, pandas as pd; warnings.filterwarnings("ignore")
DATA, OUT, w, W = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tsgcewd import *; from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA; from sklearn.svm import SVC; from sklearn.neighbors import KNeighborsClassifier as KNN; from sklearn.ensemble import RandomForestClassifier as RF; from sklearn.neural_network import MLPClassifier as MLP
C = dict(LDA=lambda s: LDA(solver='lsqr', shrinkage='auto'), SVMlinear=lambda s: SVC(kernel='linear', C=1), SVMrbf=lambda s: SVC(C=1, gamma='scale'), kNN=lambda s: KNN(5), RandomForest=lambda s: RF(300, random_state=s), SmallNet=lambda s: MLP((16,), alpha=.01, max_iter=500, random_state=s))
for j, f in enumerate(sorted(glob.glob(DATA + '/*.mat'))):
    s = os.path.basename(f)[:-4]; out = f'{OUT}/{s}.csv'
    if j % W != w or os.path.exists(out): continue
    d = sio.loadmat(f); X = d['X'].astype(float); y = d['y'].ravel(); R = []
    for r in range(10):
        for k in range(1, 6):
            t = d['folds'][:, r] != k; m = TSGCEWD(100, scaling='minmax').fit(X[t]); A, B = m.transform(X[t]), m.transform(X[~t]); c = ModeCSPClassifier().fit(A, y[t]); z = lambda M: (c._features(M) - c.mu_) / c.sd_; a, b = z(A), z(B)
            q = dict(Dataset=s.split('_')[0], Subject=s.split('_')[1], Repeat=r + 1, Fold=k, Logistic=100 * balanced_accuracy(y[~t], c.predict(B)))
            for n, g in C.items(): q[n] = 100 * balanced_accuracy(y[~t], g(1000 * r + k).fit(a, y[t]).predict(b))
            R.append(q)
    pd.DataFrame(R).to_csv(out, index=False); print(s, flush=True)
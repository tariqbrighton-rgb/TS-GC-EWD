"""Tables for the comparison of classifiers and for the live replay.

usage: python summarise.py CLASSIFIERS NETWORKS REPLAY STORED OUT [NETWORKS_200]
NETWORKS_200 holds the added check: 200 epochs on all training trials, no early stopping (option 200 of networks.py).
STORED is the result folder of the first benchmark run, with DATASET_PARTICIPANT_folds.csv for each participant.
"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy import stats

CLF, NET, LIVE, STORED, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
NAMES = dict(Logistic="Ridge logistic regression (paper)", LDA="Linear discriminant analysis", SVMlinear="Support vector machine, linear", SVMrbf="Support vector machine, radial", kNN="k-nearest neighbours",
             RandomForest="Random forest", SmallNet="Small neural network", TSGCEWD_AutoK="TS-GC-EWD", CSP_8_30="CSP", eegnet="EEGNet", shallow="ShallowConvNet")


def interval(d):
    h = stats.t.ppf(.975, len(d) - 1) * d.std(ddof=1) / len(d) ** .5
    return d.mean(), d.mean() - h, d.mean() + h


def holm(p):
    o, q, m = np.argsort(p), np.empty(len(p)), 0
    for i, j in enumerate(o):
        m = max(m, min(1, (len(p) - i) * p[j])); q[j] = m
    return q


def compare(P, ref, others):
    R = []
    for c in others:
        d = P[c] - P[ref]; m, a, b = interval(d)
        R.append(dict(Method=NAMES[c], Reference=NAMES[ref], MeanBA=P[c].mean(), ReferenceBA=P[ref].mean(), Difference=m, Low=a, High=b, p=stats.ttest_rel(P[c], P[ref]).pvalue, Better=int((d > 0).sum()), Worse=int((d < 0).sum()), N=len(d)))
    return pd.DataFrame(R)


def adjusted(T):
    return T.assign(pHolm=holm(T.p.values))


# A1: the same features, another last step
a = pd.concat([pd.read_csv(f) for f in glob.glob(CLF + "/*.csv")])
cols = [c for c in a.columns if c not in ("Dataset", "Subject", "Repeat", "Fold")]
P1 = a.groupby(["Dataset", "Subject"])[cols].mean()
T1 = adjusted(compare(P1, "Logistic", [c for c in cols if c != "Logistic"]))
P1.rename(columns=NAMES).round(4).to_csv(OUT + "/classifiers_per_participant.csv")
T1.round(5).to_csv(OUT + "/classifiers_summary.csv", index=False)
print("A1", len(P1)); print(T1.round(3).to_string())

# A2: networks on the signals, the same folds for every method
n = pd.concat([pd.read_csv(f) for f in glob.glob(NET + "/*.csv")])
ok = n.groupby(["Repeat", "Dataset", "Subject"]).size().unstack("Repeat").eq(10)
reps = [r for r in ok.columns if ok[r].all()] or list(ok.columns)
f = pd.concat([pd.read_csv(q).assign(key=os.path.basename(q)[:-10]) for q in glob.glob(STORED + "/**/*_folds.csv", recursive=True)])
f = f[f.Method.isin(["TSGCEWD_AutoK", "CSP_8_30"]) & f.Repeat.isin(reps)]
f[["Dataset", "Subject"]] = f.key.str.split("_", n=1, expand=True).values
P2 = n[n.Repeat.isin(reps)].astype(dict(Subject=str)).pivot_table(index=["Dataset", "Subject"], columns="Method", values="BA").dropna()
P2 = P2.join(f.pivot_table(index=["Dataset", "Subject"], columns="Method", values="BalancedAccuracyPercent"))
assert P2.notna().all().all(), "a participant has no stored result"
T2 = adjusted(pd.concat([compare(P2, "TSGCEWD_AutoK", ["eegnet", "shallow", "CSP_8_30"]), compare(P2, "CSP_8_30", ["eegnet", "shallow"])], ignore_index=True))
P2.rename(columns=NAMES).round(4).to_csv(OUT + "/networks_per_participant.csv")
T2.round(5).to_csv(OUT + "/networks_summary.csv", index=False)
P2.groupby("Dataset").mean().rename(columns=NAMES).round(3).to_csv(OUT + "/networks_by_dataset.csv")
print("A2", len(P2), "repeats", reps); print(T2.round(3).to_string()); print(P2.groupby("Dataset").mean().round(1).assign(n=P2.groupby("Dataset").size()))

# A2, added check: 200 epochs on all training trials, without early stopping
if len(sys.argv) > 6:
    g = pd.concat([pd.read_csv(q) for q in glob.glob(sys.argv[6] + "/*.csv")]).astype(dict(Subject=str))
    P3 = g.pivot_table(index=["Dataset", "Subject"], columns="Method", values="BA").dropna().join(P2, rsuffix="_early")
    T3 = adjusted(compare(P3, "TSGCEWD_AutoK", ["eegnet", "shallow"])).assign(EarlyStoppingBA=[P3.eegnet_early.mean(), P3.shallow_early.mean()])
    P3.to_csv(OUT + "/networks_200_epochs_per_participant.csv"); T3.round(5).to_csv(OUT + "/networks_200_epochs_summary.csv", index=False); print("A2, 200 epochs", len(P3)); print(T3.round(3).to_string())

# B: live replay
r = pd.concat([pd.read_csv(q) for q in glob.glob(LIVE + "/*.csv")]).rename(columns=dict(ds="Dataset", s="Subject"))
r.round(4).to_csv(OUT + "/replay_per_participant.csv", index=False)
R = []
for ds, g in r.groupby("Dataset"):
    P = g.pivot(index="Subject", columns="version", values="ba")
    for v in ("live 1.0", "live 0.75", "live 0.5"):
        m, lo, hi = interval(P[v] - P.offline); q = g[g.version == v]; c = interval(P[v])
        R.append(dict(Dataset=ds, FilterSeconds=float(v[5:]), DecisionAfterCue=3.5 + q.delay.median(), N=len(P), LiveBA=c[0], LiveLow=c[1], LiveHigh=c[2], OfflineBA=P.offline.mean(), Difference=m, Low=lo, High=hi,
                      p=stats.ttest_rel(P[v], P.offline).pvalue, Above70=int((P[v] >= 70).sum()), AtOrBelow50=int((P[v] <= 50).sum())))
    q = g[g.version == "live 1.0"].set_index("Subject"); on = q.fallback >= 5
    print(ds, "warning light on", on.sum(), "mean", q.ba[on].mean().round(1), "off", q.ba[~on].mean().round(1), "p", round(stats.ttest_ind(q.ba[on], q.ba[~on], equal_var=False).pvalue, 3) if on.sum() > 1 else "")
R = pd.DataFrame(R); R.round(4).to_csv(OUT + "/replay_summary.csv", index=False); print(R.round(2).T.to_string())
c = pd.concat([pd.read_csv(q) for q in glob.glob(LIVE + "/*_curve.txt")]).groupby(["ds", "time"]).ba.agg(["mean", "std", "size"]).round(3).reset_index()
c.to_csv(OUT + "/replay_accuracy_over_time.csv", index=False)
print(c[c.time.round(1).isin([0, 1, 2, 2.5, 3, 3.5, 4, 4.5])].to_string())

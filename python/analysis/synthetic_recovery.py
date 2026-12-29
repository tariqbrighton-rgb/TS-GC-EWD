import glob,os,sys,pandas as pd,numpy as np
from scipy import stats
W=sys.argv[1]; pd.set_option('display.width',230,'display.max_columns',40,'display.max_rows',400,'display.float_format','{:.4f}'.format)
R=glob.glob(W+'/z016*/R01*')[0]
t=pd.read_csv(R+'/NATIVE_TRIAL_RESULTS.csv'); s=pd.read_csv(R+'/NATIVE_SEED_RESULTS.csv')
print(t.groupby('Method').agg(n=('Seed','size'),ok=('Success','sum'),ntrial=('Trial','nunique'),sc=('Scenario','nunique'),seeds=('Seed','nunique')))
cols=['ExactK','AbsKError','Fallback','SourceCorrAll','MatchedFraction','CrosstalkProxy','BoundaryErrorHz','LegacyIFRMSE','LegacySpectralLeakage','LegacyModeMixing','LegacyMatchedCorr','ComputeSeconds','FrameError']
g=t.groupby(['Method','Scenario','Seed'])[cols].mean().reset_index()
print('NATIVE independent-test means over 80 scenario-seed runs'); print(g.groupby('Method')[cols].mean().T)
print('counts exactK'); print(g.groupby('Method').ExactK.agg(['sum','count']));print('boundary valid n');print(g.groupby('Method').BoundaryErrorHz.count())
print(g.groupby(['Scenario','Method']).ExactK.sum().unstack())
for m in ['LegacyIFRMSE','LegacyModeMixing','SourceCorrAll','LegacySpectralLeakage']:
    p=g.pivot_table(index=['Scenario','Seed'],columns='Method',values=m)
    ts=[c for c in p if 'TS' in c][0]
    for c in p:
        if c!=ts:
            d=(p[ts]-p[c]).dropna(); 
            # scenario-stratified bootstrap
            rng=np.random.default_rng(1); a=d.unstack().values
            bs=[np.nanmean([rng.choice(r,len(r)).mean() for r in a]) for _ in range(2000)]
            print(f'{m:24s} TS-{c:28s} {d.mean():+.4f} CI[{np.percentile(bs,2.5):+.4f},{np.percentile(bs,97.5):+.4f}] wins {int((d<0).sum())}/{len(d)}')
b=pd.read_csv(R+'/BRIDGE_CASE_RESULTS.csv')
print(b.Method.unique(), b.Scenario.unique())
for c in ['ExactK','Fallback','SourceCorrAll','MatchedFraction','CrosstalkProxy','EstimatedK','BoundaryErrorHz','SourceEnergyRetention']:
    print(c); print(b.pivot_table(index=['Scenario','TrueK'],columns='Method',values=c,dropna=False).dropna(how='all'))
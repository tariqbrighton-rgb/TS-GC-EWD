import os,glob,sys,numpy as np,pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); S=os.environ.get('TSGCEWD_WORK','.')
T=pd.read_csv(S+r'\out\transfer.csv',dtype={'Subject':str}); old=pd.read_csv(glob.glob(S+r'\w\**\*M_ALL_PARTICIPANT_RESULTS.csv',recursive=True)[0],dtype={'TargetSubject':str}); old=old[old.TargetStratum=='ALL']
print(old.groupby(['Direction','Condition']).size().to_string()[:700])
a=T[T.ChinaVersion=='Chinese'].merge(old,left_on=['Source','Target','Method','Subject'],right_on=['SourceDataset','TargetDataset','Condition','TargetSubject']); print('replay rows',len(a),'of',len(T[T.ChinaVersion=='Chinese']),'max |dBA|',(a.BA-a.BalancedAccuracyPercent).abs().max(),'max |dF1|',(a.F1-a.MacroF1Percent).abs().max(),'max |dB|',(a.B1-a.BoundaryHz).abs().max())
nm=lambda s:'China' if s in('Chinese','XA','XB','XA25','XB25') else s
T['S']=T.Source.map(nm); T['T']=T.Target.map(nm)
def ci(d): d=np.asarray(d); n=len(d); h=stats.t.ppf(.975,n-1)*d.std(ddof=1)/np.sqrt(n); return f'{d.mean():+.2f} [{d.mean()-h:+.2f}, {d.mean()+h:+.2f}] p={stats.ttest_1samp(d,0).pvalue:.3g}'
for (s,t),g in T.groupby(['S','T']):
    print(f'\n{s} -> {t}')
    for v in ('Chinese','XA25','XB25','XA','XB'):
        h=g[g.ChinaVersion==v]; p=h.pivot(index='Subject',columns='Method',values='BA'); A=h[h.Method=='Adaptive']; f=T[(T.ChinaVersion==v)]
        print(f'  {v:8s} n={len(p)} '+' '.join(f'{m} {p[m].mean():.2f}' for m in ('Adaptive','Fixed13','Fixed18','CSP_8_30'))+f' | F1 {A.F1.mean():.2f} one-class {int((A.NClasses==1).sum())} b1 {A.B1.iloc[0]:.2f}')
        if v in('XB',): print('      Adaptive - 13:',ci(p.Adaptive-p.Fixed13),'| - 18:',ci(p.Adaptive-p.Fixed18),'| - CSP:',ci(p.Adaptive-p.CSP_8_30),'| > 50%:',int((p.Adaptive>50).sum()))
    if t=='China': 
        q=g[g.Method=='Adaptive'].pivot(index='Subject',columns='ChinaVersion',values='BA'); print('   order effect XB-XA (28):',ci(q.XB-q.XA),'| XB25 - stored:',ci((q.XB25-q.Chinese).dropna()))
    else:
        q=g[g.Method=='Adaptive'].pivot(index='Subject',columns='ChinaVersion',values='BA'); print('   order effect XB-XA:',ci(q.XB-q.XA))
print(pd.read_csv(S+r'\out\transfer_models.csv').query("Method=='Adaptive'").to_string())
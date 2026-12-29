from common import *
f=load('z021','folds.csv'); d=load('z021','diagnostics.csv'); v=load('z021','baseline_verification.csv')
print('folds',f.shape,'subjects',f.Subject.nunique(),f.groupby('Dataset').Subject.nunique().to_dict(),'methods',f.Method.nunique(),'baseline pass',v.Pass.sum(),len(v))
p=f.groupby(['Dataset','Subject','Method']).BalancedAccuracyPercent.mean().unstack(); M=p.groupby(level=0).mean().T; M['ALL']=p.mean(); M['EQCOH']=M[[c for c in M if c!='ALL']].mean(axis=1); print(M)
rows=[]
for ref in ['AutoK','FixedK2_Adaptive']:
    for m in p.columns:
        if m==ref: continue
        for ds,h in list(p.groupby(level=0))+[('ALL',p)]:
            r=paired(h[ref]-h[m]); r.update(ref=ref,m=m,ds=ds); rows.append(r)
q=pd.DataFrame(rows); q['holm']=np.nan
for k,h in q.groupby(['ref','ds']): q.loc[h.index,'holm']=holm(h.p)
print(q[['ref','m','ds','n','mean','lo','hi','p','holm','wilcoxon','win','loss']].to_string(index=False))
print(d.groupby(['Method','Dataset']).Fallback.mean().unstack()*100)
a=d[d.Method=='AutoK']; print(a.groupby('Dataset').BoundarySource.value_counts()); print(a[a.Fallback>0].groupby('Dataset').AfterSeparationCount.value_counts()); print(a.groupby('Dataset').Ksignal.value_counts(normalize=True).unstack())
m=f[f.Method.isin(['AutoK','FixedK2_Adaptive','Fixed13','PSD_K2','CSP'])].merge(a[['Dataset','Subject','Repeat','Fold','Fallback']],on=['Dataset','Subject','Repeat','Fold'],suffixes=('','A'))
print(m.groupby(['Dataset','Method','FallbackA']).BalancedAccuracyPercent.agg(['mean','size']).unstack())
s=a.groupby(['Dataset','Subject']).Fallback.mean().reset_index(); print(s.groupby('Dataset').Fallback.apply(lambda z: dict(always=int((z==1).sum()),never=int((z==0).sum()),mixed=int(((z>0)&(z<1)).sum()))))
print(a.assign(b1=a.BoundariesHz.astype(str).str.extract(r'([\d.]+)')[0].astype(float)).groupby(['Dataset','Fallback']).b1.describe())
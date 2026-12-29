from common import *
f=pd.concat([load('z024','folds.csv',2).assign(src='core'),load('z027','folds.csv',2).assign(src='nl')],ignore_index=True); print(list(f.columns)); print(f.groupby(['src','Montage']).Subject.nunique())
k=['Dataset','Subject','Montage','Method','Repeat','Fold']; print('dups',f.duplicated(k).sum()); f=f.drop_duplicates(k,keep='last')
mv=load('z023','folds.csv',2); me=load('z013','folds.csv',2); print('MVMD',mv.groupby(['Dataset','Montage']).agg(ns=('Subject','nunique'),n=('Fold','size'))); print('MEMD',me.groupby(['Dataset','Montage']).agg(ns=('Subject','nunique'),n=('Fold','size')))
def reuse(t):
    x=load(t,'REUSED_ARCHIVE_7_FOLDS.csv'); x['Montage']='Common7'; return x
a=pd.concat([f,mv,me,reuse('z023'),reuse('z013')],ignore_index=True); a=a[a.Montage!='Common7_ArchivedReplay']
print('final dups',a.duplicated(k).sum()); print(a.groupby(['Dataset','Montage','Method']).agg(ns=('Subject','nunique'),nf=('Fold','size')).unstack('Method').ns)
p=a.groupby(['Dataset','Montage','Subject','Method']).BalancedAccuracyPercent.mean().unstack(); p.to_pickle(os.path.join(W,'r03_p.pkl')); print(p.groupby(level=[0,1]).mean())
rows=[]
for (ds,mo),h in p.groupby(level=[0,1]):
    for ref,cs in [('FixedK2_Adaptive',['MEMD','MVMD','MEWT_K2','Fixed13','PSD_K2']),('AutoK',['CSP','FBCSP','Fixed13','PSD_K2'])]:
        for m in [c for c in h.columns if c!=ref and any(z.lower() in c.lower() for z in cs)]:
            if h[m].notna().sum()>2: r=paired((h[ref]-h[m]).dropna()); r.update(ds=ds,mo=mo,ref=ref,m=m); rows.append(r)
q=pd.DataFrame(rows); print(q[['ds','mo','ref','m','n','mean','lo','hi','p','win','loss']].to_string(index=False))
for ds,h in p.groupby(level=0):
    u=h.unstack('Montage')
    for m in p.columns:
        for mo in h.index.get_level_values(1).unique():
            if mo!='Common7' and (m,mo) in u and u[(m,mo)].notna().any(): r=paired((u[(m,mo)]-u[(m,'Common7')]).dropna()); print(f"{ds:12s} {m:18s} {mo:11s}-7: {r['mean']:+.2f} [{r['lo']:+.2f},{r['hi']:+.2f}] p={r['p']:.4f} n={r['n']}")
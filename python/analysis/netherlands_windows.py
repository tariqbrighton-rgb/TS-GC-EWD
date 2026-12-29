from common import *
import warnings; warnings.filterwarnings('ignore')
R=tag('z014')
f=pd.concat([pd.read_csv(p) for p in glob.glob(R+'/R06B/*/folds.csv')]); print(f.shape,f.Window.unique(),f.Protocol.unique(),f.Method.unique())
# recompute BA from predictions
p=pd.concat([pd.read_csv(x) for x in glob.glob(R+'/R06B/*/predictions.csv')]); k=['Subject','Window','Protocol','TrainRun','TestRun','Fold','Method']
p['ok']=(p.TrueLabel==p.PredictedLabel); p['Fold']=p.Fold.fillna(-1); f['Fold']=f.Fold.fillna(-1)
r=p.groupby(k+['TrueLabel'],dropna=False).ok.mean().groupby(level=list(range(len(k))),dropna=False).mean()*100
j=f.set_index(k).BalancedAccuracyPercent.sort_index(); d=(r.reindex(j.index)-j).abs(); print('BA recompute maxdiff',d.max(),'missing',d.isna().sum())
w=f[f.Protocol.str.contains('ithin')]
g=w.groupby(['Subject','Window','TrainRun','Method']).BalancedAccuracyPercent.mean().reset_index(); g['cond']=np.where(g.TrainRun==0,'cal','fb')
h=g.groupby(['Subject','Window','cond','Method']).BalancedAccuracyPercent.mean().reset_index(); h.to_pickle(W+'/r06b.pkl'); print(h.groupby(['Window','cond','Method']).BalancedAccuracyPercent.mean().unstack())
u=h.pivot_table(index='Subject',columns=['Method','Window','cond'],values='BalancedAccuracyPercent')
rows=[]
for m in f.Method.unique():
    for win in f.Window.unique(): z=paired(u[(m,win,'fb')]-u[(m,win,'cal')]); z.update(m=m,c='fb-cal '+win); rows.append(z)
    ws=list(f.Window.unique()); e=[x for x in ws if 'arly' in x or '0-1' in x or '0_' in x]; l=[x for x in ws if 'ate' in x]
    if e and l:
        for c in ['cal','fb']: z=paired(u[(m,l[0],c)]-u[(m,e[0],c)]); z.update(m=m,c=f'late-early {c}'); rows.append(z)
        z=paired((u[(m,l[0],'fb')]-u[(m,e[0],'fb')])-(u[(m,l[0],'cal')]-u[(m,e[0],'cal')])); z.update(m=m,c='DiD'); rows.append(z)
print(pd.DataFrame(rows)[['m','c','n','mean','lo','hi','p','win','loss']].to_string(index=False))
t=f[~f.Protocol.str.contains('ithin')]; t=t.assign(pair=t.TrainRun.astype(str)+'>'+t.TestRun.astype(str)); print(t.groupby(['Window','pair','Method']).BalancedAccuracyPercent.mean().unstack())
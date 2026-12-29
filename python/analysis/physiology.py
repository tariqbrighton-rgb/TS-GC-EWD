from common import *
q=load('z015','QC.csv'); print(q.groupby(['Dataset','ContextStatus'])[['ArchivedTrials','ContextTrials']].agg(['size','sum'])); print(q[(q.Dataset=='Chinese')&(q.ContextTrials>0)])
t=load('z015','PHYSIOLOGY_TRIALS.csv'); print(t.shape,t.Policy.unique(),t.RecordingStratum.unique(),t.groupby('Dataset').Subject.nunique().to_dict(),t.Label.unique(),t.Band.unique())
t=t[(t.TrainingSelected==1)&(t.Residual==0)]
k=['Dataset','RecordingStratum','Label','Band','Policy','Subject']
g=t.groupby(k).agg(raw=('Raw100LateralDB','mean'),nat=('NativeLateralDB','mean'),mode=('ModeLateralDB','mean'),n=('ModeLateralDB','size'),sup=('PowerSupportOK','mean')).reset_index(); g['dev']=(g['mode']-g.raw).abs(); g.to_pickle(W+'/r04_g.pkl')
rows=[]
for kk,h in g[g.Policy=='FixedK2_Adaptive'].groupby(['Dataset','RecordingStratum','Label','Band']):
    r=paired(h.raw); r2=paired(h.nat); rows.append(list(kk)+[r['n'],r['mean'],r['lo'],r['hi'],r['p'],r['loss'],r2['mean'],r2['loss'],h['mode'].mean(),int((h['mode']<0).sum()),h['sup'].mean()])
print(pd.DataFrame(rows,columns='ds stratum label band n raw lo hi p neg native natneg mode modeneg support'.split()).to_string(index=False))
print(g.groupby(['Dataset','RecordingStratum','Label','Band','Policy'])[['dev','sup']].mean().unstack('Policy').to_string())
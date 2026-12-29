from common import *
import warnings; warnings.filterwarnings('ignore')
R=glob.glob(W+'/z029*/*/02_Research_Evidence/Results_and_Data')[0]
def orig(h): return pd.read_csv(glob.glob(R+'/'+h+'*')[0])
f=load('z021','folds.csv').groupby(['Dataset','Subject','Method']).BalancedAccuracyPercent.mean().unstack().reset_index(); f['Subject']=f.Subject.astype(str)
b=orig('2978bd936b5d'); b['Subject']=b.Subject.astype(str); print(b.Dataset.unique(),b.Subject[b.Dataset.str.startswith('Neth')].head(3).tolist(), f.Subject[f.Dataset=='Netherlands'].head(3).tolist())
e=orig('96e8cb76aa92'); e['Subject']=e.Subject.astype(str); print(e.Method.unique(), e.Subject[e.Dataset=='Netherlands'].head(3).tolist())
norm=lambda d: d.assign(key=d.Dataset.astype(str)+'_'+d.Subject.astype(str).str.replace(r'^(NL_?|P|S)(?=0*\d{1,2}$)','',regex=True).str.lstrip('0'))
f,b,e=map(norm,(f,b,e)); print(len(set(f.key)&set(b.key)),len(set(f.key)&set(e.key)))
E=e.pivot(index='key',columns='Method',values='MeanBA').add_prefix('E_'); m=f.set_index('key').join(b.set_index('key')[['CSP_8_30','FBCSP_9bands','FBCSP_9bands_MatchedFeatures','FBCSP_EqualWidthSameK','EWD_PSDQuantileSameK','EWD_UniformSameK','TSGCEWD_AutoK','TSGCEWD_FixedK2']]).join(E)
for a,c in [('AutoK','TSGCEWD_AutoK'),('FixedK2_Adaptive','TSGCEWD_FixedK2'),('PSD_MatchedK','EWD_PSDQuantileSameK'),('Uniform_MatchedK','EWD_UniformSameK')]: print(a,(m[a]-m[c]).abs().max())
tc=[c for c in E if 'TS' in c.upper()]; print(tc,(m.FixedK2_Adaptive-m[tc[0]]).abs().max()); m.to_pickle(W+'/bench.pkl')
def eq(d,n=20000):
    r=np.random.default_rng(7); parts=[h.values for _,h in d.groupby(m.Dataset)]; bs=np.mean([x[r.integers(0,len(x),(n,len(x)))].mean(1) for x in parts],0); return np.mean([x.mean() for x in parts]),*np.percentile(bs,[2.5,97.5])
rows=[]
names={'CSP':'CSP_8_30','FBCSP':'FBCSP_9bands','MEMD':[c for c in E if 'MEMD' in c][0],'MVMD':[c for c in E if 'MVMD' in c][0],'MEWT':[c for c in E if 'MEWT' in c][0],'Fixed13':'Fixed13','PSD_K2':'PSD_K2','PSD_MatchedK':'PSD_MatchedK'}
for a in ['AutoK','FixedK2_Adaptive']:
    for k,c in names.items():
        d=m[a]-m[c]; r=paired(d); h=stats.t.ppf(.95,93)*d.std(ddof=1)/94**.5; q=eq(d); rows.append([a,k,r['mean'],r['lo'],r['hi'],r['p'],r['wilcoxon'],r['win'],r['tie'],r['loss'],max(abs(r['mean']-h),abs(r['mean']+h)),*q])
q=pd.DataFrame(rows,columns='ref cmp mean lo hi p wilcoxon win tie loss margin90 eq eqlo eqhi'.split()); print(q.to_string(index=False)); q.to_csv(W+'/x_bench.csv',index=False)
print(m.groupby('Dataset')[['AutoK','FixedK2_Adaptive']+list(names.values())].mean().T.assign(EQ=lambda x:x.mean(axis=1)))
p=pd.read_pickle(W+'/r03_p.pkl'); print(p.groupby(level=[0,1]).size())

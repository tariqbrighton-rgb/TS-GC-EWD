import os,sys,glob,json,numpy as np,pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); S=os.environ.get('TSGCEWD_WORK','.')
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','results','figure_data')
b=pd.read_csv(D+r'\benchmark_participants.csv'); P=pd.read_csv(S+r'\out_participants.csv'); print(b.Dataset.value_counts().to_dict())
M=['AutoK','FixedK2_Adaptive','CSP','FBCSP','MEMD','MVMD','MEWT','Fixed13','Fixed18','PSD_K2']
w=P[P.Version=='XB'].pivot(index='Subject',columns='Method',values='BA').reindex(columns=M); x=P[P.Version=='XA'].pivot(index='Subject',columns='Method',values='BA').reindex(columns=M)
ch=[k for k in b.Dataset.unique() if 'hin' in k][0]; old=b[b.Dataset==ch].set_index('Subject')[M]; n=w.reset_index(); n['Dataset']=ch
N=pd.concat([n[['Dataset','Subject']+M],b[b.Dataset!=ch][['Dataset','Subject']+M]],ignore_index=True); N.to_csv(S+r'\pooled97.csv',index=False)
def ci(d): d=np.asarray(d.dropna()); k=len(d); h=stats.t.ppf(.975,k-1)*d.std(ddof=1)/k**.5; return d.mean(),d.mean()-h,d.mean()+h,k,stats.ttest_1samp(d,0).pvalue
rng=np.random.default_rng(20261224)
def eq(d,g):
    G=[d[g==c].dropna().values for c in g.unique()]; m=np.mean([q.mean() for q in G]); B=np.mean([q[rng.integers(0,len(q),(20000,len(q)))].mean(1) for q in G],0); return m,*np.percentile(B,[2.5,97.5])
for nm,Z in (('stored 94',b[['Dataset','Subject']+M]),('reprocessed 97',N)):
    print('\n'+nm); 
    for m in M:
        r='AutoK' if m in('CSP','FBCSP') else 'FixedK2_Adaptive'; d=Z[r]-Z[m]; 
        if Z[m].isna().any(): print('  ',m,'incomplete'); continue
        cm=Z.groupby('Dataset')[m].mean(); t=f'   {m:17s} all {Z[m].mean():.2f} equal {cm.mean():.2f}'
        if m not in('AutoK','FixedK2_Adaptive'): a=ci(d); e=eq(d,Z.Dataset); t+=f' | {r[:5]}- {a[0]:+.2f} [{a[1]:+.2f}, {a[2]:+.2f}] p={a[4]:.2g} | eq {e[0]:+.2f} [{e[1]:+.2f}, {e[2]:+.2f}] | W/L {(d>1e-9).sum()}/{(d<-1e-9).sum()}'
        print(t)
    a=ci(Z.AutoK-Z.FixedK2_Adaptive); print('   AutoK-K2 %+.2f [%+.2f, %+.2f]'%a[:3]); a=ci(Z.CSP-Z.FixedK2_Adaptive); print('   CSP-K2 %+.2f [%+.2f, %+.2f]'%a[:3])
print('\n25 participants, new minus stored'); 
for m in M:
    d=(w[m]-old[m]).dropna(); 
    if len(d)==25: a=ci(d); print(f'   {m}: {a[0]:+.2f} [{a[1]:+.2f}, {a[2]:+.2f}] p={a[4]:.2g}; r={np.corrcoef(w[m].reindex(old.index),old[m])[0,1]:.2f}')
F=pd.concat([pd.read_csv(f) for f in glob.glob(S+r'\out\S*_X?_core.csv')]); A=F[F.Method=='AutoK']; f=A.groupby(['Version','Subject']).Fallback.mean().unstack(0); print('\nfallback participants lower with OffsetFirst',(f.XB<f.XA-1e-9).sum(),'same',(abs(f.XB-f.XA)<1e-9).sum(),'higher',(f.XB>f.XA+1e-9).sum(),'mean diff',ci(100*(f.XB-f.XA))[:3])
for v in('XA','XB'):
    q=A[A.Version==v]; print(v,'BA fb/dd',q[q.Fallback==1].BA.mean().round(2),q[q.Fallback==0].BA.mean().round(2),'K',q.K.value_counts().to_dict(),'meanK',q.K.mean().round(2)); k=F[(F.Version==v)&(F.Method=='FixedK2_Adaptive')].groupby('Subject')[['DropMode1','DropMode2','Mode1BA','Mode2BA','BA']].mean(); print('  relies on Mode 2 in',(k.DropMode2>k.DropMode1).sum(),'of',len(k)); 
print(f.round(2).T.to_string())
mt=pd.read_csv(S+r'\out\S216_XB_core.csv'); 
nt={}; 
import scipy.io as sio
for g in sorted(glob.glob(S+r'\mat\S???.mat')): y=sio.loadmat(g,variable_names=['y'])['y'].ravel(); nt[os.path.basename(g)[:4]]=((y==1).sum(),(y==2).sum())
print({k:tuple(map(int,v)) for k,v in nt.items()}); print('total',sum(sum(v) for v in nt.values()))
J=pd.DataFrame([json.load(open(q)) for q in glob.glob(S+r'\out\origin_*.json')]); J['r24']=J.rho.map(lambda d:d['24']); print(J[['sid','clean','raw','r24','coh','medr','dc','top','med_clean','med_sim']].round(3).to_string())
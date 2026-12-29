# Bridging test (Figure 6d): the evidence around one frequency is replaced by interpolation before the partition is learned.
# Usage: python bridging_test.py Chinese|IV2a|IVa|Netherlands
import sys; from common import *; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); from tsgcewd.learner import *
import warnings; warnings.filterwarnings('ignore')
ds=sys.argv[1]
fs=glob.glob(tag('z021')+f'/{ds}_*/baseline_evidence.csv'); ev=pd.concat([pd.read_csv(x) for x in fs]); d=pd.concat([pd.read_csv(x.replace('baseline_evidence','diagnostics')) for x in fs]); d=d[d.Method=='AutoK'].set_index(['Subject','Repeat','Fold'])
num=lambda t:np.array([float(v) for v in __import__('re').findall(r'[\d.]+',t)])
bad=0;mx=0;out=[]
def bridge(v,f,c,w=1.5):
    m=np.abs(f-c)<=w; y=v.copy(); y[m]=np.interp(f[m],f[~m],v[~m]); return n01(y)
C=[None,24,12,16,20,28,32]
for key,h in ev.groupby(['Subject','Repeat','Fold']):
    h=h.sort_values('FrequencyHz'); f,q,p,c,s=[h[x].values for x in ['FrequencyHz','Q','Pn','Kn','Sn']]
    r=d.loc[key]; pk,b,fb,src,nd,na=learn(f,q,p,c,s,scaling='minmax'); ref=num(r.BoundariesHz)[1:-2]
    ok=(len(b)==len(ref)) and np.abs(np.array(b)-ref).max()<=.0051 and fb==r.Fallback; bad+=not ok
    if ok: mx=max(mx,np.abs(np.array(b)-ref).max())
    # local contrast of 24 Hz bins
    for cc in C:
        if cc is None: pp=(p,c,s,q)
        else:
            P,K,S=[bridge(v,f,cc) for v in (p,c,s)]; pp=(P,K,S,cons(P,K,S))
        pk,b,fb,src,nd,na=learn(f,pp[3],*pp[:3],scaling='minmax'); out.append((ds,)+key+(cc or 0,len(pk),fb,b[0],na,f[pp[3].argmax()]))
print(ds,'folds',len(d),'not reproduced',bad,'max boundary diff',mx)
o=pd.DataFrame(out,columns=['Dataset','Subject','Repeat','Fold','Bridge','K','Fallback','b1','AfterQ','peakQ']); o.to_csv(W+f'/bridge_{ds}.csv',index=False)
g=o.groupby('Bridge').agg(fallbackPct=('Fallback',lambda x:100*x.mean()),K2pct=('K',lambda x:100*(x==2).mean()),meanK=('K','mean'),b1med=('b1','median')); print(g)
t=o.groupby(['Bridge','Subject']).Fallback.mean().unstack(0); print('participants always/never',{c:(int((t[c]==1).sum()),int((t[c]==0).sum())) for c in t})
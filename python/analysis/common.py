import glob,os,sys,numpy as np,pandas as pd
from scipy import stats
W=os.environ.get('TSGCEWD_RESULTS','.')  # folder with the unpacked result archives, one per run (z014, z015, ...)
pd.set_option('display.width',240,'display.max_columns',40,'display.max_rows',400,'display.float_format','{:.4f}'.format)
def tag(t): return glob.glob(os.path.join(W,t+'*','*'))[0]
def boot(d,n=10000,seed=1):
    d=np.asarray(d,float); d=d[~np.isnan(d)]; r=np.random.default_rng(seed)
    m=d[r.integers(0,len(d),(n,len(d)))].mean(1); return np.percentile(m,[2.5,97.5])
def paired(d):
    d=np.asarray(d,float); d=d[~np.isnan(d)]; n=len(d); m=d.mean(); se=d.std(ddof=1)/np.sqrt(n); h=stats.t.ppf(.975,n-1)*se
    p=stats.ttest_1samp(d,0).pvalue if se>0 else np.nan
    try: w=stats.wilcoxon(d).pvalue
    except Exception: w=np.nan
    return dict(n=n,mean=m,lo=m-h,hi=m+h,p=p,wilcoxon=w,win=int((d>0).sum()),tie=int((d==0).sum()),loss=int((d<0).sum()))
def holm(p):
    p=np.asarray(p,float); o=np.argsort(p); a=np.empty(len(p)); r=0
    for i,k in enumerate(o): r=max(r,(len(p)-i)*p[k]); a[k]=min(1,r)
    return a
def load(t,name,depth=1):
    pat=os.path.join(tag(t),*(['*']*depth),name); L=[]
    for f in glob.glob(pat):
        x=pd.read_csv(f)
        if depth==2: x['Montage']=os.path.basename(os.path.dirname(f))
        L.append(x)
    return pd.concat(L,ignore_index=True)
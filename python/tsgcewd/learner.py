"""Partition learner of TS-GC-EWD: from three evidence curves to K, the mode centres and the boundaries.

This is a translation of the MATLAB learner in matlab/core. It reproduced all 4,700 stored
partitions of the main benchmark (largest boundary difference 0.005 Hz).

f        frequencies in Hz (4-40 Hz)
p, c, s  normalised power, cross-spectral concentration and trial stability (0-1)
q        consensus of the three (see cons)
learn()  returns centres, boundaries, fallback flag, source, detected peaks, peaks after the quality test

scaling  how candidate peaks are compared before weak ones are removed
         'relative' (version 1.1): divided by the best candidate
         'minmax' (version 1.0, used for the results in the paper): min-max scaling. The weakest candidate
         gets the value zero and is always removed, so two clean peaks end in the fallback rule.
"""
import numpy as np
EPS=2.0**-52
def n01(x):
    x=np.asarray(x,float); d=x.max()-x.min(); return (x-x.min())/d if d>EPS else np.zeros_like(x)
def sm(x,w):
    w=max(1,int(round(w))); n=len(x)
    if w<=1 or n<=2: return x.copy()
    if w%2==0: w+=1
    w=min(w,n); w=w-1 if w%2==0 else w
    h=w//2; c=np.concatenate([[0],np.cumsum(x)]); i=np.arange(n); a=np.maximum(0,i-h); b=np.minimum(n,i+h+1)
    return (c[b]-c[a])/(b-a)
def rel(x):
    x=np.asarray(x,float); m=x.max(); return x/m if m>EPS else np.zeros_like(x)
SCALE={'relative':rel,'minmax':n01}
def rnd(x): return int(np.floor(x+.5))
def cons(P,K,S): return n01(sm(P**.65*(.05+K)**2.5*(.05+S)**1.5,3))
def cluster(f,score,K):
    s=n01(score); w=s**2; w[s<.05]=0
    if w.sum()<=EPS: return np.linspace(f.min()+1,f.max()-1,K)
    w=w/w.sum(); cw=np.cumsum(w)/w.sum(); c=np.array([f[np.argmax(cw>=p)] if (cw>=p).any() else f[-1] for p in np.linspace(.15,.85,K)])
    for _ in range(60):
        lab=np.abs(f[:,None]-c).argmin(1); m=c.copy()
        for k in range(K):
            i=lab==k
            if w[i].sum()>EPS: m[k]=(f[i]*w[i]).sum()/w[i].sum()
        m=np.sort(m)
        if np.abs(m-c).max()<1e-4: break
        c=m
    lab=np.abs(f[:,None]-c).argmin(1)
    return np.sort([c[k] if not (lab==k).any() else f[lab==k][s[lab==k].argmax()] for k in range(K)])
def ispk(y):
    p=np.zeros(len(y),bool); p[1:-1]=(y[1:-1]>y[:-2])&(y[1:-1]>=y[2:]); return p
def discover(f,q,p,c,s,minK=2,maxK=10,scaling='relative'):
    sc01=SCALE[scaling]
    q,p,c,s=map(n01,(q,p,c,s)); df=np.diff(f).mean()
    rs=n01(n01(.5*q+.18*p+.18*c+.14*s)*(.35+.35*c+.30*s))
    W=[max(3,rnd(3*k)) for k in range(1,7)]; W=[v+1 if v%2==0 else v for v in W]
    C=np.array([n01(sm(rs,w)) for w in W]); fine=C[0]; r=rnd(1.5/df); n=len(f)
    prom=lambda L:np.array([fine[j]-fine[max(0,j-r):min(n,j+r+1)].min() for j in L])
    loc=np.where(ispk(fine))[0]
    if len(loc): loc=loc[(fine[loc]>=max(.03,.05*fine.max()))&(prom(loc)>=.010)]
    nd=len(loc); src='persistent'; fb=0; na=np.nan
    if nd==0: return cluster(f,rs,minK),1,'weighted-cluster-fallback',nd,na,rs
    cf=f[loc]; pers=[]
    PK=[ispk(y) for y in C]
    for x,j in zip(cf,loc):
        v=[];h=0
        for y,pk in zip(C,PK):
            m=pk&(np.abs(f-x)<=2.0)
            if m.any(): h+=1; v.append(y[m].max())
            else: v.append(y[j])
        pers.append(.6*h/len(W)+.4*np.mean(v))
    pers=np.array(pers); Q=sc01(fine[loc]*(.35+.25*c[loc]+.25*s[loc]+.15*p[loc])*(.5+.5*pers)*(.5+.5*sc01(prom(loc))))
    fl=max(.05,.2*Q.max()); k=(pers>=.2)&(Q>=fl)
    if k.sum()<minK: k=Q>=fl
    na=int(k.sum()); cf=cf[k]; Q=Q[k]
    if na<minK: return cluster(f,rs,minK),1,'coverage-repair',nd,na,rs
    o=np.argsort(-Q,kind='stable'); sel=[];sq=[]
    for x,y in zip(cf[o],Q[o]):
        if all(abs(x-z)>=1.5 for z in sel): sel.append(x); sq.append(y)
        if len(sel)>=maxK: break
    if len(sel)<minK: return cluster(f,rs,minK),1,'cluster-repair',nd,na,rs
    sel=np.array(sel);sq=np.array(sq); M=min(len(sel),maxK); T=sq[:M].sum()+EPS; cu=np.cumsum(sq[:M])/T
    Kc=np.argmax(cu>=.98)+1 if (cu>=.98).any() else M; Kc=max(minK,min(Kc,M)); best=-9e9;bK=Kc
    for K in range(minK,M+1):
        sc=sq[:K].sum()/T-.04*K-.08*np.maximum(0,1.5-np.diff(np.sort(sel[:K]))).sum()/1.5+(.04 if K==Kc else 0)
        if sc>best: best=sc;bK=K
    o=np.argsort(sel[:bK]); pk=sel[:bK][o]; pq=sq[:bK][o]
    while len(pk)>minK:
        rem=None;K=len(pk)
        for i in range(1,K-1):
            if pq[i]<.18*max(pq[i-1],pq[i+1]): rem=i;break
        if rem is None:
            d=np.diff(pk);i=d.argmin()
            if d[i]<1.5: rem=i if pq[i]<=pq[i+1] else i+1
        if rem is None:
            for i in range(K-1):
                m=(f>=pk[i])&(f<=pk[i+1])
                if m.any() and min(pq[i],pq[i+1])-rs[m].min()<.04*pq.max(): rem=i if pq[i]<=pq[i+1] else i+1;break
        if rem is None: break
        pk=np.delete(pk,rem);pq=np.delete(pq,rem)
    return pk,0,src,nd,na,rs
def svmb(f,q,p,c,s,l,r):
    L=l+.75;R=r-.75;mid=(l+r)/2
    i=(f>=L)&(f<=R)
    if R<=L or not i.any(): return mid
    V=n01(.55*n01(q[i])+.2*n01(p[i])+.15*n01(c[i])+.1*n01(s[i])); ff=f[i]; lo=V<=V.min()+.3*(V.max()-V.min()+EPS)
    x=ff[lo];v=V[lo];h=.5*max(r-l,EPS); m=(v.max()-v+EPS)*np.exp(-1.2*((x-mid)/h)**2)/(1+.35*np.abs(x-mid)/h)
    b=np.median(x) if m.sum()<=EPS else (x*m).sum()/m.sum(); return max(L,min(R,b))
def learn(f,q,p,c,s,maxK=10,scaling='relative'):
    pk,fb,src,nd,na,rs=discover(f,q,p,c,s,2,maxK,scaling); return pk,[svmb(f,q,p,c,s,pk[i],pk[i+1]) for i in range(len(pk)-1)],fb,src,nd,na

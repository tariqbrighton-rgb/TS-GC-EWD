# cleaned epochs vs raw recordings: trial matching, then 24-Hz amplitude against raw DC offset of the same trial and channel
import warnings; warnings.simplefilter('ignore')
import sys,os,glob,json,numpy as np,scipy.io as sio,h5py
from scipy.signal import butter,sosfiltfilt
from scipy.stats import spearmanr
S=os.environ.get('TSGCEWD_WORK','.'); H=os.path.join(os.environ.get('TSGCEWD_DATA','.'),'Chinese_Data')
sos=butter(4,[6,20],'bandpass',fs=512,output='sos'); w=np.hanning(2048); t=np.arange(2048)/512
def nrm(Z): Z=sosfiltfilt(sos,Z,axis=-1)[...,256:-256]; Z=Z/(np.linalg.norm(Z,axis=-1,keepdims=True)+1e-12); return Z.reshape(len(Z),-1)/np.sqrt(Z.shape[1])
def cx(Z,f): return 2*((Z-Z.mean(-1,keepdims=True))*w@np.exp(-2j*np.pi*f*t))/w.sum()
for sid in sys.argv[1:]:
    M=sio.loadmat(S+f'/mat/{sid}.mat'); A=sio.loadmat(S+f'/mat/{sid}_A59.mat')['A59'].astype(float); y=M['y'].ravel(); DC=M['DC'].astype(float); lab=[str(q.labels).strip().upper() for q in sio.loadmat(sorted(glob.glob(S+f'/pub/{sid}_MI*.set.part'))[0],squeeze_me=True,struct_as_record=False)['EEG'].chanlocs]
    f=h5py.File(H+f'/{sid}_MI_left_right_clean.mat','r'); X=np.array(f['X']); cl=[''.join(map(chr,f[r][()].ravel())) for r in np.array(f['chanlabels']).ravel()]; yc=np.array(f['y']).ravel(); ts=np.array(f['times_sec']).ravel(); f.close()
    ax=[i for i,n in enumerate(X.shape) if n==59][0]; tr=[i for i,n in enumerate(X.shape) if n==len(yc) and i!=ax][0]; X=np.transpose(X,(tr,ax,3-tr-ax)).astype(float)[:,:,np.where(ts>=-1e-8)[0][:2048]]
    o=[[c.strip().upper() for c in cl].index(l) for l in lab]; X=X[:,o]
    ref=abs(X.mean(1)).max()/X.std()
    R=nrm(X)@nrm(A).T; n,m=R.shape; V=np.where(yc[:,None]==y[None],R,-9.0); T=np.full((n+1,m+1),-1e9); T[0]=0  # order-preserving, label-consistent assignment maximising summed correlation
    for a in range(1,n+1):
        for b in range(a,m+1): T[a,b]=max(T[a,b-1],T[a-1,b-1]+V[a-1,b-1])
    j=np.zeros(n,int); b=m
    for a in range(n,0,-1):
        while T[a,b]==T[a,b-1]: b-=1
        j[a-1]=b-1; b-=1
    rm=R[np.arange(n),j]; other=np.median(R); ok=np.ones(n,bool); top=float((R.argmax(1)==j).mean())
    j=j[ok]; Xo=X[ok]; Ao=A[j]; D=abs(DC[j]-DC[j].mean(1,keepdims=True)); 
    r={}; amp={f0:abs(cx(Xo,f0)) for f0 in (20,22,24,26,28)}; sim=cx(Ao,24); real=cx(Xo,24)
    rho={f0:spearmanr(D.ravel(),amp[f0].ravel())[0] for f0 in amp}
    c=np.vdot(sim.ravel(),real.ravel())/np.linalg.norm(sim)/np.linalg.norm(real)
    pt=np.array([abs(np.vdot(sim[a],real[a]))/np.linalg.norm(sim[a])/np.linalg.norm(real[a]) for a in range(len(sim))]); an=np.degrees([np.angle(np.vdot(sim[a],real[a])) for a in range(len(sim))]); se=M['ses'].ravel()[j]; print(sid,'per-trial coherence median %.3f IQR %.3f-%.3f'%tuple(np.percentile(pt,[50,25,75])),{int(k):(round(float(np.median(an[se==k])),0),round(float(np.median(pt[se==k])),2),int((se==k).sum())) for k in np.unique(se)}); continue

    r=dict(sid=sid,clean=len(yc),raw=len(y),matched=int(ok.sum()),labelok=float((y[R.argmax(1)]==yc).mean()),top=top,null=float(other),rmin=float(rm.min()),order=bool((np.diff(j)>0).all()),medr=float(np.median(rm)),avgref=float(ref),dc=float(np.median(abs(DC))),rho=rho,rhosim=float(spearmanr(abs(sim).ravel(),abs(real).ravel())[0]),coh=float(abs(c)),phase=float(np.degrees(np.angle(c))),med_clean=float(np.median(abs(real))),med_sim=float(np.median(abs(sim))),chan=float(spearmanr(D.mean(0),amp[24].mean(0))[0]))
    json.dump(r,open(S+f'/out/origin_{sid}.json','w')); print(json.dumps(r))
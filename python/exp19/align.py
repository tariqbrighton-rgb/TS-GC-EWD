import warnings; warnings.simplefilter('ignore')
import os,glob,sys,h5py,numpy as np,scipy.io as sio
from scipy.signal import butter,sosfiltfilt
S=os.environ.get('TSGCEWD_WORK','.'); H=os.path.join(os.environ.get('TSGCEWD_DATA','.'),'Chinese_Data')
sos=butter(4,[6,20],'bandpass',fs=512,output='sos'); C=['FC1','FC2','C3','CZ','C4','CP1','CP2']
for sid in sys.argv[1:]:
    f=h5py.File(H+f'/{sid}_MI_left_right_clean.mat','r'); X=np.array(f['X']); cl=[''.join(map(chr,f[r][()].ravel())).strip().upper() for r in np.array(f['chanlabels']).ravel()]; yc=np.array(f['y']).ravel(); t=np.array(f['times_sec']).ravel(); f.close()
    ax=[i for i,n in enumerate(X.shape) if n==59][0]; tr=[i for i,n in enumerate(X.shape) if n==len(yc) and i!=ax][0]; X=np.transpose(X,(tr,ax,3-tr-ax)).astype(float)[:,[cl.index(c) for c in C]]
    M=sio.loadmat(S+f'/mat/{sid}.mat',variable_names=['XA','y']); A=M['XA'].astype(float); y=M['y'].ravel()  # raw window starts 1.5 s before cue
    x=sosfiltfilt(sos,X-X.mean(-1,keepdims=True)); a=sosfiltfilt(sos,A-A.mean(-1,keepdims=True)); x=x[...,200:200+1200]; n=1200; res=[]
    xn=x/np.linalg.norm(x,axis=-1,keepdims=True); L=range(0,A.shape[-1]-n,8); best=None
    for l in L:
        b=a[...,l:l+n]; b=b/np.linalg.norm(b,axis=-1,keepdims=True); R=np.einsum('ict,jct->ij',xn,b)/7; m=np.median(R.max(1)); 
        if best is None or m>best[0]: best=(m,l,R)
    m,l,R=best; j=R.argmax(1); off=(200-l)/512+1.5 if False else (l-200)/512-1.5
    print(sid,'clean samples',X.shape[-1],'times_sec %.4f to %.4f'%(t[0],t[-1]),'| best alignment: first cleaned sample is at %.3f s relative to the raw cue'%off,'| median r %.3f'%m,'labels agree %.3f'%(y[j]==yc).mean(),'order kept',bool((np.diff(j)>0).all()))
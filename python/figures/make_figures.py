# Regenerates every new figure of the revision from the CSV files in results/figure_data.  Usage: python make_figures.py [name ...]
import os,sys,numpy as np,pandas as pd,matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','..','results','figure_data'); O=os.path.join(H,'out'); os.makedirs(O,exist_ok=True)
BL,RD,PU,GN,OR,MG,GR,INK,SUB='#0B4FD0','#F0203C','#7A1FA2','#006B33','#F06000','#C40070','#7B828C','#000000','#333333'
# one strong colour per family of methods, one per cohort and one per mode, the same in every figure
def fam(m):
    m=m.lower()
    if any(k in m for k in('ts-gc','autok','fixedk2','learner','adaptive','frozen')): return BL
    if any(k in m for k in('memd','mvmd','mewt')): return PU
    if 'csp' in m: return RD
    return GN
CC={'China':OR,'Austria':GN,'Germany IVa':PU,'Netherlands':BL}; MK={'China':'o','Austria':'s','Germany IVa':'^','Netherlands':'D'}
mpl.rcParams.update({'font.family':'Arial','font.size':8.5,'axes.titlesize':9,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':7.8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.9,'xtick.major.width':.9,'ytick.major.width':.9,'xtick.major.size':3,'ytick.major.size':3,'axes.edgecolor':'#000000','text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'legend.frameon':True,'legend.facecolor':'white','legend.edgecolor':'none','legend.framealpha':1,'legend.borderpad':.15,'axes.titlelocation':'left','axes.axisbelow':True,'mathtext.fontset':'custom','mathtext.it':'Arial:italic','mathtext.rm':'Arial'})
C=['China','Austria','Germany IVa','Netherlands']; MM=1/25.4
rd=lambda n:pd.read_csv(f'{D}/{n}.csv')
def save(fig,n):
    fig.savefig(f'{O}/{n}.pdf'); fig.savefig(f'{O}/{n}.png',dpi=600); plt.close(fig); print(n)
def tag(ax,l,t='',dx=0): ax.set_title(f'({l}) {t}',fontsize=9,fontweight='bold',pad=6)
def ci(x):
    x=np.asarray(x,float); x=x[~np.isnan(x)]; m=x.mean(); h=stats.t.ppf(.975,len(x)-1)*x.std(ddof=1)/len(x)**.5 if len(x)>1 else 0; return m,m-h,m+h
def strip(ax,x,v,col,w=.26,s=11,seed=0,marker='o',mean=True,alpha=.75):
    v=np.asarray(v,float); v=v[~np.isnan(v)]; r=np.random.default_rng(seed+abs(int(100*x))); j=r.uniform(-w,w,len(v)) if len(v)>12 else np.linspace(-w*.75,w*.75,len(v))
    ax.scatter(x+j,v,s=s,c=col,alpha=alpha,lw=.25,edgecolors='white',marker=marker,zorder=2)
    if mean: m,l,h=ci(v); ax.plot([x,x],[l,h],c=INK,lw=1.8,zorder=4,solid_capstyle='butt'); ax.scatter([x],[m],s=28,marker='D',c='white',edgecolors=INK,linewidths=1.3,zorder=5)
WB=dict(facecolor='white',edgecolor='none',pad=1.2)
def grid(ax,a='y'): ax.grid(axis=a,color='#DADADA',lw=.6)
def example():
    d=rd('example_partitions'); fig,A=plt.subplots(3,2,figsize=(178*MM,150*MM),sharex=True,constrained_layout=True)
    for j,(lab,tt) in enumerate([('data-driven','Austria A09: data-driven partition'),('fallback','China S213: fallback partition')]):
        h=d[d.Example==lab]; f=h.FrequencyHz; b=h.Boundary.iloc[0]; an=[h.Anchor1.iloc[0],h.Anchor2.iloc[0]]; col=BL if j==0 else OR
        a=A[0,j]; a.plot(f,h.Power,c=INK,lw=1.8,label=r'power $\bar p$'); a.plot(f,h.Concentration,c=GN,lw=1.8,ls='--',label=r'concentration $\kappa$'); a.plot(f,h.Stability,c=PU,lw=1.8,ls=':',label='stability $v$'); tag(a,'ab'[j],tt)
        a=A[1,j]; a.plot(f,h.Consensus,c=INK,lw=1.8,label='consensus $q$'); a.plot(f,h.Support,c=col,lw=2,label=r'support $u_{\mathrm{EEG}}$')
        for k,x in enumerate(an): a.plot([x],[np.interp(x,f,h.Support)],marker='^' if j==0 else 's',c=col,ms=8,mec=INK,mew=.8,ls='none',label=('selected peaks' if j==0 else 'fallback centres') if k==0 else None)
        a.plot([b,b],[-.03,1.1],c=INK,lw=1.4,ls='--'); a.text(b+.7,1.05,f'$b_1$ = {b:.2f} Hz',fontsize=8,va='bottom'); tag(a,'cd'[j],'Support and selected centres'); a.set_ylim(-.03,1.12)
        a=A[2,j]; g=np.linspace(4,50,1200); r=lambda c,t=1.5:np.where(g>=c+t,1,np.where(g<=c-t,0,.5-.5*np.cos(np.pi*(g-c+t)/(2*t)))); U=[1-r(b),r(b)*(1-r(40)),r(40)]; S=np.sqrt(sum(u**2 for u in U)+2**-52)
        for u,l,cc,ls in zip(U,['Mode 1 $H_1$','Mode 2 $H_2$','residual'],[MG,BL,GR],['-','-','--']): a.plot(g,u/S,c=cc,lw=2,ls=ls,label=l)
        a.axvspan(8,13,color='#d9d9d9',alpha=.55,lw=0); a.axvspan(13,30,color='#efefef',alpha=.8,lw=0); a.text(10.5,1.08,'mu',ha='center',fontsize=8,color=INK); a.text(21.5,1.08,'beta',ha='center',fontsize=8,color=INK); a.set_ylim(-.03,1.18); tag(a,'ef'[j],'Shared filter bank'); a.set_xlabel('Frequency (Hz)')
    for a in A.ravel(): a.set_xlim(4,50); 
    for i,l in enumerate(['Normalised evidence (0–1)','Normalised evidence (0–1)','Filter gain (0–1)']):
        A[i,0].set_ylabel(l)
        for j in (0,1): A[i,j].set_ylim(-.03,[1.3,1.42,1.42][i]); A[i,j].set_yticks([0,.5,1]); A[i,j].legend(loc='upper left',fontsize=7.6,ncol=3,columnspacing=.9,handlelength=1.7,handletextpad=.4,borderaxespad=.1)
    save(fig,'fig02_auto_k_examples')
MS=['TS-GC-EWD','MEWT-like','MEMD-full']
def synth():
    d=rd('synthetic_runs'); ms=list(d.Method.unique()); print(ms)
    key=lambda n:[m for m in ms if all(k in m.lower() for k in n)][0]
    od=[('TS-GC-EWD',key(['ts'])),('Adapted MEWT',key(['mewt'])),('MEMD',key(['memd'])),('MVMD, shared $K$',[m for m in ms if 'mvmd' in m.lower() and 'autok' in m.lower()][0]),('MVMD, oracle $K$',[m for m in ms if 'mvmd' in m.lower() and ('oracle' in m.lower() or 'true' in m.lower())][0]),('MVMD, $K$-sweep',[m for m in ms if 'mvmd' in m.lower() and ('sweep' in m.lower() or 'search' in m.lower())][0])]
    fig,A=plt.subplots(2,4,figsize=(178*MM,140*MM),constrained_layout=True); A=A.ravel()
    y=np.arange(6)[::-1]
    for ax,(c,t,xl,log) in zip(A,[('ExactK','Mode count','Exact $K$ (% of trials)',0),('BoundaryErrorHz','Boundary','Abs. error (Hz)',0),('LegacyIFRMSE','Frequency','IF RMSE (Hz)',1),('LegacyModeMixing','Mixing','Index (a.u.)',0),('SourceCorrAll','Recovery','Correlation',0),('LegacySpectralLeakage','Leakage','Index (a.u.)',1),('ComputeSeconds','Run time','Time (s)',1)]):
        for yy,(l,m) in zip(y,od):
            v=d[d.Method==m][c].dropna().values; col=BL if l.startswith('TS') else PU
            if c=='ExactK':
                p=v.mean(); bs=v[np.random.default_rng(5).integers(0,len(v),(10000,len(v)))].mean(1); lo,hi=np.percentile(bs,[2.5,97.5]); ax.barh(yy,100*p,height=.62,color=col); ax.plot([100*lo,100*hi],[yy,yy],c=INK,lw=1); ax.text(100*hi+2 if hi<.8 else 3,yy,f'{100*p:.2f}',va='center',fontsize=7.8,color=INK if hi<.8 else 'white',fontweight='bold')
            else:
                r=np.random.default_rng(3); ax.scatter(v,yy+r.uniform(-.24,.24,len(v)),s=6,c=col,alpha=.6,lw=0); b=ax.boxplot([v],positions=[yy],vert=False,widths=.55,showfliers=False,whis=(5,95),medianprops=dict(color=INK,lw=2),boxprops=dict(lw=1,color=INK),whiskerprops=dict(lw=1,color=INK),capprops=dict(lw=1,color=INK)); ax.scatter([v.mean()],[yy],marker='D',s=20,c='white',edgecolors=INK,linewidths=1.1,zorder=6)
                if c=='BoundaryErrorHz': ax.text(1.0,yy+.31,f'$n$={len(v)}',transform=ax.get_yaxis_transform(),fontsize=7,ha='right',va='bottom',color=INK)
        if log: ax.set_xscale('log')
        ax.set_yticks(y,[l for l,_ in od] if ax in (A[0],A[4]) else []); ax.set_xlabel(xl); tag(ax,'abcdefg'[list(A).index(ax)],t); grid(ax,'x'); ax.set_ylim(-.6,5.6)
    A[0].set_xlim(0,105)
    b=rd('bridge_runs'); b=b[b.TrueK>=1]; ms=b.Method.unique(); print(ms); ax=A[7]; nm=[('EEG learner',[m for m in ms if 'Frozen' in m][0]),('Synthetic learner',[m for m in ms if '45' in m][0]),('Quantile, same $K$',[m for m in ms if 'PSD' in m or 'uantile' in m][0]),('Uniform, same $K$',[m for m in ms if 'niform' in m][0]),('Fixed 13 Hz',[m for m in ms if '13' in m][0]),('Fixed 18 Hz',[m for m in ms if '18' in m][0])]
    for yy,(l,m) in zip(y,nm):
        v=b[b.Method==m].SourceCorrAll.dropna().values; r=np.random.default_rng(3); ax.scatter(v,yy+r.uniform(-.24,.24,len(v)),s=6,c=BL if 'learner' in l else GN,alpha=.6,lw=0); ax.boxplot([v],positions=[yy],vert=False,widths=.55,showfliers=False,whis=(5,95),medianprops=dict(color=INK,lw=2),boxprops=dict(lw=1),whiskerprops=dict(lw=1),capprops=dict(lw=1)); ax.scatter([v.mean()],[yy],marker='D',s=20,c='white',edgecolors=INK,linewidths=1.1,zorder=6)
    ax.set_yticks(y,['EEG learner','Synth. learner','Quantile','Uniform','13 Hz','18 Hz']); ax.set_xlabel('Correlation'); ax.set_ylim(-.6,5.6); tag(ax,'h','EEG learner'); grid(ax,'x')
    save(fig,'fig03_synthetic_independent')
def bench():
    d=rd('benchmark_participants'); M=[('CSP','CSP'),('FBCSP','FBCSP'),('MEMD','MEMD'),('MVMD','MVMD'),('Adapted MEWT','MEWT'),('Fixed 13 Hz','Fixed13'),('Power quantile','PSD_K2'),('TS-GC-EWD, $K$=2','FixedK2_Adaptive'),('TS-GC-EWD, Auto-$K$','AutoK')]
    fig=plt.figure(figsize=(178*MM,170*MM),constrained_layout=True); G=fig.add_gridspec(2,1,height_ratios=[1.25,1]); g1=G[0].subgridspec(1,4); g2=G[1].subgridspec(1,2,width_ratios=[1,1])
    y=np.arange(9)[::-1]
    for i,c in enumerate(C):
        ax=fig.add_subplot(g1[i]); h=d[d.Dataset==c]
        for yy,(l,m) in zip(y,M):
            v=h[m].values; col=fam(l); r=np.random.default_rng(1); jj=r.uniform(-.25,.25,len(v)) if len(v)>12 else np.linspace(-.2,.2,len(v)); ax.scatter(v,yy+jj,s=9,c=col,alpha=.7,lw=0); mm,lo,hi=ci(v); ax.plot([lo,hi],[yy,yy],c=INK,lw=1.7,zorder=4); ax.scatter([mm],[yy],marker='D',s=24,c='white',edgecolors=INK,linewidths=1.2,zorder=5)
        ax.axvline(50,c=SUB,lw=.7,ls='--'); ax.set_yticks(y,[l for l,_ in M] if i==0 else []); ax.set_xlim(28,103); ax.set_xticks([40,60,80,100]); ax.set_xlabel('Balanced accuracy (%)'); tag(ax,'abcd'[i],f"{c.replace('Germany IVa','Germany')} ($n$={len(h)})"); grid(ax,'x')
    x=rd('bench_contrasts'); nm={'CSP':'CSP','FBCSP':'FBCSP','MEMD':'MEMD','MVMD':'MVMD','MEWT':'Adapted MEWT','Fixed13':'Fixed 13 Hz','PSD_K2':'Power quantile, $K$=2'}
    for i,(ref,t) in enumerate([('AutoK','Auto-$K$ minus comparator'),('FixedK2_Adaptive','$K$=2 minus comparator')]):
        ax=fig.add_subplot(g2[i]); h=x[x.ref==ref].set_index('cmp'); yy=np.arange(len(nm))[::-1]
        for k,(m,l) in zip(yy,nm.items()):
            r=h.loc[m]; ax.plot([r.lo,r.hi],[k+.16]*2,c=BL,lw=2.2); ax.scatter([r['mean']],[k+.16],c=BL,s=34,zorder=3,label='each participant equal' if m=='CSP' else None); ax.plot([r.eqlo,r.eqhi],[k-.18]*2,c=OR,lw=2.2); ax.scatter([r['eq']],[k-.18],c=OR,edgecolors=OR,s=30,marker='s',zorder=3,label='each cohort equal' if m=='CSP' else None)
        ax.axvline(0,c=SUB,lw=.8); ax.set_yticks(yy,list(nm.values()) if i==0 else []); ax.set_xlabel('Paired difference in balanced accuracy (pp)'); tag(ax,'ef'[i],t); grid(ax,'x'); ax.set_xlim(-4.2,13)
        ax.set_ylim(-.6,7.5); ax.legend(loc='upper right',ncol=2,columnspacing=1,handletextpad=.2,borderaxespad=0)
    save(fig,'fig04_benchmark_participants')
def ablation():
    d=rd('benchmark_participants'); fb=rd('fallback_by_variant').pivot(index='Method',columns='Dataset',values='Fallback')
    M=[('No concentration','NoConcentration'),('No power','NoPower'),('No trial stability','NoStability'),('Power only','PowerOnly'),('Single scale','SingleScale'),('Midpoint boundary','Midpoint'),('Fixed $K$=2','FixedK2_Adaptive'),('Uniform, same $K$','Uniform_MatchedK'),('Power quantile, same $K$','PSD_MatchedK'),('Fixed 13 Hz','Fixed13'),('Fixed 18 Hz','Fixed18')]
    fig,A=plt.subplots(1,6,figsize=(178*MM,112*MM),constrained_layout=True,gridspec_kw=dict(width_ratios=[1,1,1,1,1,1.25])); y=np.arange(11)[::-1].astype(float); y[:6]+=.6
    def eq(m):
        r=np.random.default_rng(7); P=[(h.AutoK-h[m]).values for _,h in d.groupby('Dataset')]; b=np.mean([x[r.integers(0,len(x),(20000,len(x)))].mean(1) for x in P],0); return np.mean([x.mean() for x in P]),*np.percentile(b,[2.5,97.5])
    for i,c in enumerate(C+['Equal cohort weight']):
        ax=A[i]; h=d[d.Dataset==c]
        for yy,(l,m) in zip(y,M):
            if i<4: v=(h.AutoK-h[m]).values; r=np.random.default_rng(2); ax.scatter(np.clip(v,-13,13),yy+(r.uniform(-.25,.25,len(v)) if len(v)>12 else np.linspace(-.2,.2,len(v))),s=6,c=BL if yy>5.5 else GN,alpha=.6,lw=0); mm,lo,hi=ci(v)
            else: mm,lo,hi=eq(m)
            ax.plot([max(lo,-13),min(hi,13)],[yy,yy],c=INK,lw=1.9,zorder=4); ax.scatter([mm],[yy],c='white',edgecolors=INK,marker='D',s=20,linewidths=1.2,zorder=5)
        ax.axvline(0,c=SUB,lw=.8); ax.set_xlim(*((-13.5,13.5) if i<4 else (-3.2,3.2))); ax.set_yticks(y,[l for l,_ in M] if i==0 else []); tag(ax,'abcde'[i],['China','Austria','Germany','Netherl.','Equal'][i]); grid(ax,'x'); ax.set_ylim(-.6,11.2)
        ax.set_xlabel('Diff. (pp)'); ax.axhline((y[5]+y[6])/2,c='#777',lw=.9)
    ax=A[5]; K=['AutoK','NoConcentration','NoPower','NoStability','PowerOnly','SingleScale']; mk=dict(zip(C,['o','s','^','D']))
    yl=np.arange(6)[::-1]
    for q,c in enumerate(C): ax.scatter([fb.loc[k,c] for k in K],yl+(1.5-q)*.2,marker=mk[c],s=34,c=CC[c],edgecolors='white',linewidths=.5,label=c,zorder=3)
    ax.set_yticks(yl,['Auto-$K$','No conc.','No power','No stab.','Power only','1 scale'],fontsize=7.6); ax.set_xlabel('Fallback folds (%)'); ax.set_xlim(-4,100); ax.set_ylim(-.5,5.5); tag(ax,'f','Fallback'); grid(ax,'x'); h_,l_=ax.get_legend_handles_labels(); fig.legend(h_,l_,loc='outside lower right',ncol=4,handletextpad=.1,columnspacing=1.2)
    save(fig,'fig05_real_eeg_ablation')
def comp24():
    e=rd('evidence_participants'); s=rd('irasa_participants'); b=rd('bridging_participants'); p=rd('partition_folds'); p=p[p.Method=='AutoK']
    fig=plt.figure(figsize=(178*MM,150*MM),constrained_layout=True); G=fig.add_gridspec(2,6); a1=fig.add_subplot(G[0,:3]); a2=fig.add_subplot(G[0,3:]); a3=fig.add_subplot(G[1,:2]); a4=fig.add_subplot(G[1,2:4]); a5=fig.add_subplot(G[1,4:])
    st=dict(zip(C,[(OR,'-'),(GN,'--'),(PU,':'),(BL,'-')]))
    for ax,df,v in [(a1,e,'Q'),(a2,s,'ExcessDB')]:
        for u,h in df[df.Dataset=='China'].groupby('Subject'): ax.plot(h.FrequencyHz,h[v],c=OR,alpha=.28,lw=.7)
        for c in C: h=df[df.Dataset==c].groupby('FrequencyHz')[v].median(); ax.plot(h.index,h,c=st[c][0],ls=st[c][1],lw=2.3,label=c)
        ax.set_xlabel('Frequency (Hz)'); grid(ax)
    a1.set_xlim(4,40); a1.set_ylabel('Consensus evidence $q$ (0–1)'); tag(a1,'a','Consensus evidence'); a1.legend(loc='upper center',ncol=2); a1.set_ylim(0,1.35); a1.set_yticks([0,.2,.4,.6,.8,1])
    a2.set_xlim(5,31); a2.set_ylabel('Power above aperiodic (dB)'); tag(a2,'b','Periodic excess, C3 and C4 (IRASA)'); a2.text(25.2,16.5,'24 Hz',fontsize=9,bbox=WB); a2.legend(loc='upper left')
    x=s[(s.Dataset=='China')&(s.FrequencyHz.round(2)==24)].set_index('Subject').ExcessDB; f=b[(b.Dataset=='China')&(b.Bridge==0)].set_index('Subject').Fallback*100; j=pd.concat([x,f],axis=1).dropna(); r=stats.spearmanr(j.iloc[:,0],j.iloc[:,1]); print('rho',r,len(j))
    a3.scatter(j.iloc[:,0],j.iloc[:,1],c=OR,s=32,alpha=.85,lw=.6,edgecolors='white'); a3.set_xlabel('Excess at 24 Hz (dB)'); a3.set_ylabel('Folds using fallback (%)'); tag(a3,'c','Chinese participants'); a3.text(.98,.42,f'$n$={len(j)}\nSpearman $\\rho$={r.statistic:.2f}\n$p$={r.pvalue:.4f}',transform=a3.transAxes,ha='right',va='center',bbox=WB); grid(a3)
    B=[0,12,16,20,24,28,32]; g=b.groupby(['Dataset','Bridge']).Fallback.mean().unstack()*100; lb=['none']+[str(q) for q in B[1:]]
    for c in C: a4.plot(range(7),g.loc[c,B],marker={'China':'o','Austria':'s','Germany IVa':'^','Netherlands':'D'}[c],ms=6.5,c=st[c][0],ls=st[c][1],lw=1.8,mec='white',mew=.5,label=c)
    a4.set_xticks(range(7),lb); a4.set_xlabel('Bridged frequency (Hz)'); a4.set_ylabel('Folds using fallback (%)'); a4.set_ylim(0,125); a4.set_yticks([0,20,40,60,80,100]); tag(a4,'d','Bridging test'); grid(a4); a4.legend(loc='upper center',fontsize=7.2,ncol=2,columnspacing=.8,handlelength=1.6,borderaxespad=.1); a4.text(.4,46,f'24 Hz: {g.loc["China",24]:.1f}%',fontsize=8.5,bbox=WB)
    k=0; tk=[]; 
    for c in C:
        for fl,col in [(0,BL),(1,OR)]:
            v=p[(p.Dataset==c)&(p.Fallback==fl)].groupby('Subject').b1.median().values; q=p[(p.Dataset==c)&(p.Fallback==fl)].b1
            rr=np.random.default_rng(1); a5.scatter(k+rr.uniform(-.25,.25,len(v)),v,s=10,c=col,alpha=.7,lw=0); a5.plot([k-.33,k+.33],[q.median()]*2,c=INK,lw=2.2); k+=1
        tk.append(k-1.5); k+=.5
    a5.set_xticks(tk,['China','Austria','Germ.','Neth.']); a5.set_ylabel('First boundary (Hz)'); tag(a5,'e','Boundary by origin'); grid(a5); a5.scatter([],[],c=BL,s=22,label='data-driven'); a5.scatter([],[],c=OR,s=22,label='fallback'); a5.legend(loc='upper center',ncol=2,fontsize=7.4,handletextpad=.1,columnspacing=.8,borderaxespad=.1); a5.set_ylim(3,38)
    save(fig,'fig06_fallback_24hz')
def reliance():
    g=rd('reliance_participants'); fig=plt.figure(figsize=(178*MM,155*MM),constrained_layout=True); G=fig.add_gridspec(2,4,height_ratios=[1,1])
    for i,c in enumerate(C):
        h=g[g.Dataset==c]; ax=fig.add_subplot(G[0,i])
        for x,(k,col) in enumerate([('FullBA',GR),('Mode1OnlyBA',MG),('Mode2OnlyBA',BL)]): strip(ax,x,h[k],col)
        ax.axhline(50,c=SUB,lw=.7,ls='--'); ax.set_xticks([0,1,2],['both','Mode 1','Mode 2']); ax.set_ylim(33,102); ax.set_xlim(-.5,2.5); grid(ax); tag(ax,'abcd'[i],f"{c.replace('Germany IVa','Germany')} ($n$={len(h)})")
        if i==0: ax.set_ylabel('Balanced accuracy (%)')
        else: ax.set_yticklabels([])
    ax=fig.add_subplot(G[1,:2]); t=[]; x=0
    for c in C:
        h=g[g.Dataset==c]; strip(ax,x,h.perm1,MG,w=.3); strip(ax,x+1,h.perm2,BL,w=.3); t.append(x+.5); x+=2.6
    ax.axhline(0,c=SUB,lw=.8); ax.set_xticks(t,['China','Austria','Germany','Netherl.']); ax.set_ylabel('Loss of balanced accuracy\nafter permuting one mode (pp)'); grid(ax); tag(ax,'e','Reliance of the trained decoder'); ax.scatter([],[],c=MG,s=26,label='Mode 1 permuted'); ax.scatter([],[],c=BL,s=26,label='Mode 2 permuted'); ax.legend(loc='upper left',ncol=2); ax.set_ylim(-7,58)
    ax=fig.add_subplot(G[1,2:]); 
    for l,m,cc,ff in [(c,MK[c],CC[c],0) for c in C]:
        h=g[g.Dataset==l]
        for full in [0,1]:
            z=h[(h.FallbackFraction>=.5)==bool(full)]; ax.scatter(z.MedianBoundaryHz,z.perm1-z.perm2,marker=m,s=30,facecolors=cc if full else 'white',edgecolors=cc,linewidths=1.3,alpha=.9,label=None)
        ax.scatter([],[],marker=m,s=30,facecolors='white',edgecolors=cc,linewidths=1.3,label=l)
    ax.scatter([],[],marker='o',s=28,c=SUB,label='filled: fallback ≥50%'); ax.axhline(0,c=SUB,lw=.8); ax.axvspan(8,13,color='#e9e9e9',lw=0,zorder=0); ax.text(10.5,-46,'mu',ha='center',color=INK); ax.set_xlabel('Median learned boundary (Hz)'); ax.set_ylabel('Mode 1 minus Mode 2 loss (pp)'); tag(ax,'f','Reliance against boundary'); grid(ax); ax.legend(loc='upper left',fontsize=7.4,ncol=2,columnspacing=.8,handletextpad=.2,borderaxespad=.1); ax.set_ylim(-48,66)
    save(fig,'fig07_mode_reliance')
def physio():
    p=rd('physiology_participants'); q=rd('peak_capture_participants'); k=rd('peaks_participants'); an=rd('anchors'); f=rd('partition_folds')
    fig=plt.figure(figsize=(178*MM,160*MM),constrained_layout=True); G=fig.add_gridspec(2,6); a=[fig.add_subplot(G[0,:3]),fig.add_subplot(G[0,3:]),fig.add_subplot(G[1,:2]),fig.add_subplot(G[1,2:4]),fig.add_subplot(G[1,4:])]
    S=[('Austria','T','Austria\ntraining'),('Austria','E','Austria\nevaluation'),('Netherlands','Calibration','Netherl.\ncalibration'),('Netherlands','Feedback','Netherl.\nfeedback')]
    b=p[(p.Band.str.lower().str.contains('beta'))&(p.Label==2)]
    for i,(d,s,l) in enumerate(S):
        h=b[(b.Dataset==d)&(b.RecordingStratum==s)&(b.Policy=='FixedK2_Adaptive')]; strip(a[0],i-.2,h.raw,OR,w=.14); strip(a[0],i+.2,h['mode'],BL,w=.14); a[0].text(i,1.7,f'{int((h.raw<0).sum())}/{len(h)}\nnegative',ha='center',fontsize=7.8,bbox=WB)
        print(d,s,len(h),ci(h.raw),ci(h['mode']))
    a[0].axhline(0,c=SUB,lw=.8); a[0].set_xticks(range(4),[x[2] for x in S]); a[0].set_ylabel('Right-hand beta, C3−C4 (dB)'); tag(a[0],'a','Beta lateralisation'); grid(a[0]); a[0].set_ylim(-2.6,3.1); a[0].scatter([],[],c=OR,s=24,label='original EEG'); a[0].scatter([],[],c=BL,s=24,label='adaptive Mode 2'); a[0].legend(loc='upper center',ncol=2,borderaxespad=0)
    P=[('PSD_K2','power quantile'),('FixedK2_Adaptive','adaptive'),('Fixed13','13 Hz'),('Fixed18','18 Hz')]; col=dict(zip([x[0] for x in P],[MG,BL,GN,PU]))
    for i,(d,s,l) in enumerate(S):
        for j,(m,_) in enumerate(P): h=b[(b.Dataset==d)&(b.RecordingStratum==s)&(b.Policy==m)]; v=np.maximum(h.dev.values,1e-6); x=i+(j-1.5)*.21; r=np.random.default_rng(1); a[1].scatter(x+r.uniform(-.06,.06,len(v)),v,s=8,c=col[m],alpha=.7,lw=0,marker='o'); a[1].plot([x-.08,x+.08],[v.mean()]*2,c=INK,lw=2.2)
    a[1].set_yscale('log'); a[1].set_ylim(1e-6,60)
    for m,l in P: a[1].scatter([],[],s=24,c=col[m],label=l)
    a[1].legend(loc='upper center',ncol=4,fontsize=7.2,handletextpad=.05,columnspacing=.7,borderaxespad=0); a[1].set_xticks(range(4),[x[2] for x in S]); a[1].set_ylabel('|Mode − original| (dB)'); tag(a[1],'b','Preservation error'); grid(a[1])
    z=q[(q.Band=='Mu')].pivot_table(index=['Dataset','Subject'],columns='Policy',values='HeldOutPeakCapture')*(100 if q.HeldOutPeakCapture.max()<=1.01 else 1); PP=[('PSD_K2','Quantile'),('Fixed13','13 Hz'),('AutoK','Auto-$K$'),('FixedK2_Adaptive','$K$=2'),('MEWT','MEWT'),('Fixed18','18 Hz')]
    for i,(m,l) in enumerate(PP): strip(a[2],i,z[m],fam(m),w=.3,s=8)
    a[2].set_xticks(range(6),[l for _,l in PP],fontsize=7.6,rotation=45,ha='right',rotation_mode='anchor'); a[2].set_ylabel('Mu-peak power in one mode (%)'); a[2].set_ylim(35,103); tag(a[2],'c',f'Mu capture ($n$={len(z)})'); grid(a[2])
    kk=k[(k.Band=='Mu')&(k.Region=='MotorC3C4')].set_index(['Dataset','Subject']).PeakHz; bb=f[(f.Method=='FixedK2_Adaptive')&(f.Repeat==1)].groupby(['Dataset','Subject']).b1.median(); j=pd.concat([kk,bb],axis=1).dropna().reset_index(); r=stats.spearmanr(j.PeakHz,j.b1); print('mu-boundary',r,len(j))
    for l,m,cc in [(c,MK[c],CC[c]) for c in C]: h=j[j.Dataset==l]; a[3].scatter(h.PeakHz,h.b1,marker=m,s=24,facecolors=cc,edgecolors='white',linewidths=.4,alpha=.85,label={'Germany IVa':'Germany','Netherlands':'Netherl.'}.get(l,l))
    a[3].plot([7,14],[7,14],c=SUB,lw=.8,ls='--'); a[3].set_xlabel('Mu-peak frequency (Hz)'); a[3].set_ylabel('Learned boundary (Hz)'); a[3].set_ylim(4,40); tag(a[3],'d','Boundary and mu peak'); grid(a[3]); a[3].legend(loc='upper left',fontsize=7.2,ncol=2,columnspacing=.4,handletextpad=.05,borderaxespad=.1); a[3].text(.03,.74,f'Spearman $\\rho$={r.statistic:.2f}, $n$={len(j)}',transform=a[3].transAxes,bbox=WB)
    e=an[an.Policy.isin(['FixedK2_Adaptive'])]; x=0; tk=[]
    for c in C:
        for fl,cc in [(0,BL),(1,OR)]:
            h=e[(e.Dataset==c)&(e.Fallback==fl)]; n=len(h); v=100*h.Supported.astype(float).mean(); a[4].bar(x,v,width=.8,color=cc); a[4].text(x,v+2,f'{int(h.Supported.astype(float).sum())}/{n}',ha='center',va='bottom',fontsize=7.2,rotation=90); x+=1
        tk.append(x-1.5); x+=.6
    a[4].set_xticks(tk,['China','Austria','Germ.','Neth.']); a[4].set_ylim(0,118); a[4].set_yticks([0,20,40,60,80,100]); a[4].set_ylabel('Centres with a peak (%)'); tag(a[4],'e','Selected centres'); grid(a[4]); a[4].bar([0],[0],color=BL,label='data-driven'); a[4].bar([0],[0],color=OR,label='fallback'); a[4].legend(loc='upper center',ncol=2,fontsize=7.2,handlelength=1,columnspacing=.7,borderaxespad=.1)
    save(fig,'fig08_physiology')
def general():
    s=rd('session_participants'); s=s[s.TestRecording=='E']; l=rd('loro_participants'); t=rd('transfer_participants')
    fig=plt.figure(figsize=(178*MM,150*MM),constrained_layout=True); G=fig.add_gridspec(2,4); a=fig.add_subplot(G[0,:2]); b=fig.add_subplot(G[0,2:]); P=['Adaptive','Fixed13','Fixed18']; L=['Adaptive','Fixed 13 Hz','Fixed 18 Hz']
    w=s.pivot(index='Subject',columns='Condition',values='BalancedAccuracy')
    for u,r in w.iterrows(): a.plot(range(3),r[P],c='#9AA0A8',lw=.9,zorder=1)
    for i,k in enumerate(P): strip(a,i,w[k],[BL,GN,PU][i],w=.0,s=26)
    a.set_xticks(range(3),L); a.axhline(50,c=SUB,lw=.7,ls='--'); a.set_ylabel('Balanced accuracy (%)'); tag(a,'a','Austria: new session ($n$=9)'); grid(a); a.set_xlim(-.5,2.5)
    for i,k in enumerate(['Adaptive_BA_percent','Fixed13_BA_percent','Fixed18_BA_percent']): strip(b,i,l[k],[BL,GN,PU][i],w=.25,s=16)
    b.set_xticks(range(3),L); b.axhline(50,c=SUB,lw=.7,ls='--'); tag(b,'b','Netherlands: new run ($n$=55)'); grid(b); b.set_xlim(-.5,2.5); a.set_ylim(30,102); b.set_ylim(30,102)
    for i,(d,n) in enumerate([('CHINA_TO_IV2A','China to Austria'),('IV2A_TO_CHINA','Austria to China'),('CHINA_TO_NETHERLANDS','China to Neth.'),('NETHERLANDS_TO_CHINA','Neth. to China')]):
        ax=fig.add_subplot(G[1,i]); h=t[t.Direction==d]
        for x,m in enumerate(P+['CSP_8_30']): strip(ax,x,h[h.Method==m].BalancedAccuracyPercent,[BL,GN,PU,RD][x],w=.25,s=12)
        ax.axhline(50,c=SUB,lw=.7,ls='--'); ax.set_ylim(30,102); ax.set_xticks(range(4),['Adaptive','13 Hz','18 Hz','CSP'],rotation=35,ha='right',rotation_mode='anchor'); tag(ax,'cdef'[i],n); grid(ax); ax.set_xlabel(f'$n$={h.TargetSubject.nunique()}')
        if i==0: ax.set_ylabel('Balanced accuracy (%)')
        else: ax.set_yticklabels([])
    save(fig,'fig09_generalisation')
def raw19():
    sp=rd('x19_spectra'); og=rd('x19_origin'); P=rd('x19_participants'); T=rd('x19_transfer'); fig,A=plt.subplots(2,3,figsize=(178*MM,155*MM),constrained_layout=True); A=A.ravel(); r=np.random.default_rng(1); a=A[0]
    for v,c,l in(('XA',OR,'resampled first'),('XB',BL,'offset removed first')):
        z=sp[sp.Version==v].pivot(index='Hz',columns='Subject',values='ExcessDB'); a.plot(z.index,z,c=c,lw=.6,alpha=.3); a.plot(z.index,z.median(axis=1),c=c,lw=2.6,label=l)
    a.set_xlim(5,31); a.set_ylim(top=a.get_ylim()[1]*1.28); a.set_xlabel('Frequency (Hz)'); a.set_ylabel('Power above aperiodic (dB)'); a.legend(loc='upper left',borderaxespad=.1); tag(a,'a','Two processing orders')
    a=A[1]
    for i,k in enumerate((20,22,24,26,28)): v=og[og.FrequencyHz==k].SpearmanRho.values; a.scatter(i+r.uniform(-.2,.2,len(v)),v,s=20,c=OR if k==24 else GR,alpha=.8,lw=0); a.plot([i-.32,i+.32],[np.median(v)]*2,c=INK,lw=2.4)
    a.axhline(0,c=SUB,lw=.8,ls='--'); a.set_xticks(range(5),['20','22','24','26','28']); a.set_xlabel('Frequency (Hz)'); a.set_ylabel(r'Spearman $\rho$ with raw offset'); a.set_ylim(-.4,1.05); tag(a,'b','Origin in the offset')
    def pair(a,x,y,yl,l,t,k0=None):
        for u,w in zip(x,y): a.plot([0,1],[u,w],c='#9AA0A8',lw=.8,zorder=1)
        a.scatter(np.zeros(len(x)),x,s=24,c=OR,alpha=.85,lw=0,zorder=2); a.scatter(np.ones(len(y)),y,s=24,c=BL,alpha=.85,lw=0,zorder=2)
        for q,v in((-.2,x),(1.2,y)): m,lo,hi=ci(v); a.plot([q,q],[lo,hi],c=INK,lw=1.9); a.scatter([q],[m],marker='D',s=30,c='white',edgecolors=INK,linewidths=1.3,zorder=5)
        a.set_xlim(-.45,1.45); a.set_xticks([0,1],['resampled\nfirst','offset re-\nmoved first']); a.set_ylabel(yl); tag(a,l,t)
        if k0 is not None: a.axhline(k0,c=SUB,lw=.8,ls='--')
    g=lambda v,m,c:P[(P.Version==v)&(P.Method==m)].set_index('Subject')[c].sort_index()
    pair(A[2],100*g('XA','AutoK','Fallback'),100*g('XB','AutoK','Fallback'),'Fallback folds (%)','c','Fallback partitions')
    a=A[3]; ms=[('Auto-$K$','AutoK'),('$K$=2','FixedK2_Adaptive'),('CSP','CSP'),('FBCSP','FBCSP'),('MEWT','MEWT'),('13 Hz','Fixed13'),('18 Hz','Fixed18'),('Quantile','PSD_K2')]
    for i,(l,m) in enumerate(ms[::-1]): d=g('XB',m,'BA')-g('XA',m,'BA'); a.scatter(d,i+r.uniform(-.22,.22,len(d)),s=11,c=fam(m),alpha=.7,lw=0); mm,lo,hi=ci(d); a.plot([lo,hi],[i,i],c=INK,lw=1.9); a.scatter([mm],[i],marker='D',s=26,c='white',edgecolors=INK,linewidths=1.3,zorder=5)
    a.axvline(0,c=SUB,lw=.8,ls='--'); a.set_yticks(range(8),[l for l,_ in ms[::-1]]); a.set_xlabel('Change in accuracy (pp)'); tag(a,'d','Effect on decoding')
    pair(A[4],*[g(v,'FixedK2_Adaptive','Drop1')-g(v,'FixedK2_Adaptive','Drop2') for v in('XA','XB')],'Mode 1 minus Mode 2 loss (pp)','e','Mode reliance',0)
    a=A[5]; nm=lambda s:'China' if s in('XA','XB') else s; Q=T[T.ChinaVersion.isin(['XA','XB'])&(T.Method=='Adaptive')].copy(); Q['S']=Q.Source.map(nm); Q['T']=Q.Target.map(nm); lab=[]
    for i,(s,t_,l) in enumerate((('China','IV2a','China\nto Au.'),('IV2a','China','Au. to\nChina'),('China','Netherlands','China\nto Ne.'),('Netherlands','China','Ne. to\nChina'))):
        for k,(v,c) in enumerate((('XA',OR),('XB',BL))): b=Q[(Q.S==s)&(Q['T']==t_)&(Q.ChinaVersion==v)].BA.values; q=i+(-.21 if k==0 else .21); a.scatter(q+r.uniform(-.13,.13,len(b)),b,s=11,c=c,alpha=.7,lw=0); mm,lo,hi=ci(b); a.plot([q,q],[lo,hi],c=INK,lw=1.9); a.scatter([q],[mm],marker='D',s=24,c='white',edgecolors=INK,linewidths=1.3,zorder=5)
        lab.append(l)
    a.set_xlim(-.55,3.55); a.axhline(50,c=SUB,lw=.8,ls='--'); a.set_xticks(range(4),lab); a.set_ylabel('Balanced accuracy (%)'); tag(a,'f','Transfer')
    for a in A: grid(a,'x' if a is A[3] else 'y')
    save(fig,'fig10_china_reprocessed')
def s_bridge():
    b=rd('bridge_runs'); lab={}; sc=list(dict.fromkeys(b.Scenario)); ms=[('EEG learner','FrozenEEGLearner40',BL),('Quantile, same $K$','PSDQuantileSameK',GN),('Uniform, same $K$','UniformSameK',PU),('Fixed 13 Hz','Fixed13Hz',RD)]
    fig,A=plt.subplots(1,3,figsize=(178*MM,130*MM),constrained_layout=True,sharey=True,gridspec_kw=dict(width_ratios=[1,.9,1.3])); y=np.arange(len(sc))[::-1]; e=b[b.Method=='FrozenEEGLearner40'].groupby('Scenario'); K=b.groupby('Scenario').TrueK.first()
    print(sc); nice=lambda s:{'NullColored':'Coloured noise only','OneMu':'One mu source','TwoStable':'Two stable sources','TwoJitter05':'Two, jitter 0.5 Hz','TwoJitter10':'Two, jitter 1.0 Hz','TwoJitter20':'Two, jitter 2.0 Hz','TwoClose':'Two close sources','ThreeStable':'Three stable sources','FourStable':'Four stable sources','RegionalThree':'Three region-specific','TwoLowSNR':'Two, low SNR','TwoUnstableNuisance':'Two, unstable nuisance'}[s]
    r=np.random.default_rng(1)
    for yy,s in zip(y,sc):
        h=b[(b.Method=='FrozenEEGLearner40')&(b.Scenario==s)]; A[0].scatter(h.EstimatedK,yy+r.uniform(-.25,.25,len(h)),s=16,c=BL,alpha=.75,lw=0); A[0].plot([K[s]]*2,[yy-.4,yy+.4],c=INK,lw=2.2); A[1].barh(yy,100*h.Fallback.mean(),color=OR,height=.6); A[1].text(100*h.Fallback.mean()+2,yy,f'{100*h.Fallback.mean():.0f}',va='center',fontsize=8)
        for (l,m,c),mk,dy in zip(ms,'oD^s',(.3,.1,-.1,-.3)):
            v=b[(b.Method==m)&(b.Scenario==s)].SourceCorrAll.dropna()
            if len(v): A[2].plot([v.min(),v.max()],[yy+dy]*2,c='#A9AEB5',lw=1,zorder=1); A[2].scatter([v.mean()],[yy+dy],marker=mk,s=34,facecolors=c,edgecolors='white',linewidths=.5,zorder=3,label=l if s==sc[-1] else None)
    A[0].set_yticks(y,[f'{nice(s)} ($K$={int(K[s])})' for s in sc]); A[0].set_xlabel('Selected mode count $K$'); tag(A[0],'a','Mode count, 10 seeds'); A[1].set_xlim(0,112); A[1].set_xlabel('Runs using fallback (%)'); tag(A[1],'b','Fallback'); A[2].set_xlim(.05,1.02); A[2].set_xlabel('Source correlation'); tag(A[2],'c','Source recovery'); h_,l_=A[2].get_legend_handles_labels(); fig.legend(h_,l_,loc='outside lower right',ncol=4)
    for a in A: grid(a,'x')
    save(fig,'figS_bridge_scenarios')
def s_expo():
    d=rd('exponent_sensitivity'); fig,A=plt.subplots(2,3,figsize=(178*MM,115*MM),constrained_layout=True); print(d.to_string())
    P=[('AlphaPower','power exponent',.65),('BetaConcentration','concentration exponent',2.5),('GammaStability','stability exponent',1.5)]
    for j,(c,l,b0) in enumerate(P):
        o=[x for x,_,_ in P if x!=c]; z={x:y for x,_,y in P}
        for bl,mk,cc,n in [('NativeSensitivity','o',RD,'synthetic learner'),('BridgeSensitivity','s',BL,'EEG learner')]:
            h=d[(d.Block==bl)&np.isclose(d[o[0]],z[o[0]])&np.isclose(d[o[1]],z[o[1]])].sort_values(c)
            A[0,j].plot(h[c],100*h.ExactK,marker=mk,c=cc,lw=2,ms=6,label=n); A[1,j].plot(h[c],h.SourceCorrAll,marker=mk,c=cc,lw=2,ms=6,label=n)
        for a in A[:,j]: a.axvline(b0,c=SUB,ls='--',lw=.7); grid(a)
        A[0,j].set_ylim(50,100); A[1,j].set_ylim(.7,1); A[1,j].set_xlabel(l[0].upper()+l[1:]); tag(A[0,j],'abc'[j],'Mode count'); tag(A[1,j],'def'[j],'Source recovery')
    A[0,0].set_ylabel('Exact mode count (%)'); A[1,0].set_ylabel('Source correlation'); A[0,0].legend(loc='lower left'); save(fig,'figS_exponent_sensitivity')
def s_mont():
    v=rd('montage_participants'); x=rd('montage_contrasts'); fig,A=plt.subplots(1,4,figsize=(178*MM,95*MM),constrained_layout=True,sharey=True)
    S=['Common 7','16 channel','Original','Full']; yy=np.arange(4)[::-1]
    for i,(m,l) in enumerate([('MVMD','MVMD'),('MEMD','MEMD'),('MEWT','Ad. MEWT'),('PSD_K2','Quantile')]):
        ax=A[i]; h=x[(x.ref=='FixedK2_Adaptive')&(x.cmp==m)].set_index('set')
        for k,s in zip(yy,S):
            r=h.loc[s]
            if m=='MEMD' and s in('Original','Full'): ax.text(.5,k,'not run for\nall cohorts',transform=ax.get_yaxis_transform(),ha='center',va='center',fontsize=8,color=INK); continue
            ax.plot([r.lo,r.hi],[k+.13]*2,c=BL,lw=2.2); ax.scatter(r['mean'],k+.13,c=BL,s=34,zorder=3,label='participants, equal weight' if k==3 else None); ax.plot([r.eqlo,r.eqhi],[k-.13]*2,c=OR,lw=2.2); ax.scatter(r['eq'],k-.13,c=OR,edgecolors=OR,marker='s',s=30,zorder=3,label='cohorts, equal weight' if k==3 else None)
        ax.axvline(0,c=SUB,lw=.8); tag(ax,'abcd'[i],f'{l}'); ax.set_xlabel('Difference (pp)'); grid(ax,'x'); ax.set_ylim(-.5,3.6)
    A[0].set_yticks(yy,['7 channels','16 channels','Original\n(20/22/21/16)','Full\n(59/22/118/16)']); h_,l_=A[0].get_legend_handles_labels(); fig.legend(h_,l_,loc='outside lower center',ncol=2); save(fig,'figS_montage')
def s_24():
    s=rd('irasa_participants'); f=rd('bridging_participants'); f=f[(f.Dataset=='China')&(f.Bridge==0)].set_index('Subject').Fallback; s=s[s.Dataset=='China']; fig,A=plt.subplots(5,5,figsize=(178*MM,190*MM),constrained_layout=True,sharex=True,sharey=True)
    for a,(u,h) in zip(A.ravel(),s.groupby('Subject')):
        a.plot(h.FrequencyHz,10*np.log10(h.TotalPSD),c=BL,lw=1.6,label='total'); a.plot(h.FrequencyHz,10*np.log10(h.AperiodicPSD),c=OR,lw=1.6,ls='--',label='aperiodic'); a.axvline(24,c=INK,lw=.8,ls=':'); a.set_title(f'{u}: {100*f[u]:.0f}% fallback',fontsize=7.6,pad=3); a.set_xlim(5,31)
    h_,l_=A[0,0].get_legend_handles_labels(); fig.legend(h_,l_,loc='outside upper center',ncol=2); fig.supxlabel('Frequency (Hz)',fontsize=8.5); fig.supylabel('Power spectral density (dB, common reference across panels)',fontsize=8.5); save(fig,'figS_china_spectra')
def s_regions():
    k=rd('peaks_participants'); R=['FrontoCentral','C3','MidlineCz','C4','CentroParietal']; L=['FC1/FC2','C3','Cz','C4','CP1/CP2']; fig,A=plt.subplots(2,4,figsize=(178*MM,120*MM),constrained_layout=True)
    for i,b in enumerate(['Mu','Beta']):
        for j,c in enumerate(C):
            h=k[(k.Band==b)&(k.Dataset==c)].pivot_table(index='Subject',columns='Region',values='PeakHz').reindex(columns=R); a=A[i,j]
            for u,r in h.iterrows(): a.plot(range(5),r.values,c='#A9AEB5',lw=.6,zorder=1)
            for x,q in enumerate(R):
                v=h[q].dropna().values; a.scatter(x+np.random.default_rng(1).uniform(-.12,.12,len(v)),v,s=12,c=CC[c],alpha=.8,lw=0); 
                if len(v): a.plot([x-.3,x+.3],[np.median(v)]*2,c=INK,lw=2.2)
            a.set_xticks(range(5),L if i else ['']*5,rotation=40,ha='right',rotation_mode='anchor'); a.set_ylim(*((7.5,13.5) if i==0 else (12.5,30.5))); tag(a,'abcdefgh'[4*i+j],f"{c.replace('Germany IVa','Germany').replace('Netherlands','Netherl.')}, {b.lower()}"); grid(a)
        A[i,0].set_ylabel('Periodic peak (Hz)')
    save(fig,'figS_regional_peaks')
def s_time():
    d=rd('timing_participants_ms'); M=[('CSP','CSP'),('Fixed 13 Hz','Fixed13'),('Power quantile','PSD_K2'),('Adapted MEWT','MEWT'),('TS-GC-EWD, $K$=2','FixedK2_Adaptive'),('TS-GC-EWD, Auto-$K$','AutoK'),('FBCSP','FBCSP')]; print(d.Method.unique()); fig,A=plt.subplots(1,2,figsize=(178*MM,85*MM),constrained_layout=True,sharey=True); y=np.arange(7)[::-1]
    for a,c,l,g in [(A[0],'TrainModelWallSeconds','Training one model (ms)','a'),(A[1],'InferenceModelWallSeconds','Processing one held-out trial (ms)','b')]:
        for yy,(n,m) in zip(y,M):
            v=d[d.Method==m][c].values; a.scatter(v,yy+np.random.default_rng(1).uniform(-.25,.25,len(v)),s=9,c=fam(n),alpha=.65,lw=0); a.plot([np.median(v)]*2,[yy-.36,yy+.36],c=INK,lw=2.4); a.text(1.01,yy,f'{np.median(v):.3g}',transform=a.get_yaxis_transform(),ha='left',va='center',fontsize=8)
        a.set_xscale('log'); a.set_xlabel(l); tag(a,g,'Training' if g=='a' else 'Single-trial processing'); grid(a,'x')
    A[0].set_yticks(y,[n for n,_ in M]); save(fig,'figS_timing')
def s_nl():
    d=rd('nl_windows_participants'); W=list(d.Window.unique()); print(W); o=[w for w in W if 'rig' in w]+[w for w in W if 'arly' in w]+[w for w in W if 'ate' in w]; fig,A=plt.subplots(1,3,figsize=(178*MM,95*MM),constrained_layout=True,sharey=True); M=[('Auto-$K$','AutoK'),('Quantile','PSD_K2'),('13 Hz','Fixed13'),('CSP','CSP'),('FBCSP','FBCSP')]
    for a,w,g,t in zip(A,o,'abc',['0.5–3.5 s, both','Before feedback','During feedback']):
        for x,(n,m) in enumerate(M):
            for q,(c,col) in enumerate([('cal',OR),('fb',BL)]): strip(a,x+(q-.5)*.42,d[(d.Window==w)&(d.cond==c)&(d.Method==m)].BalancedAccuracyPercent,col,w=.13,s=7)
        a.axhline(50,c=SUB,lw=.7,ls='--'); a.set_xticks(range(5),[n for n,_ in M],rotation=30,ha='right',rotation_mode='anchor'); tag(a,g,t); grid(a)
    A[0].set_ylabel('Balanced accuracy (%)'); A[0].scatter([],[],c=OR,s=24,label='calibration run'); A[0].scatter([],[],c=BL,s=24,label='feedback runs'); h_,l_=A[0].get_legend_handles_labels(); fig.legend(h_,l_,loc='outside lower center',ncol=2); save(fig,'figS_nl_windows')
def s_exp11():
    d=rd('exp11_participants'); print(d.Band.unique(),d.Class.unique()); fig,A=plt.subplots(1,2,figsize=(178*MM,85*MM),constrained_layout=True); x=0; T=[]
    for b,n in [([z for z in d.Band.unique() if 'mu' in z][0],'mu'),([z for z in d.Band.unique() if 'beta' in z][0],'beta')]:
        for c,l in [(1,'left'),(2,'right')]: h=d[(d.Band==b)&(d.Class==c)]; strip(A[0],x,h.Contrast_dB,{('mu',1):GN,('mu',2):PU,('beta',1):OR,('beta',2):BL}[n,c],w=.25,s=24); T.append(f'{n},\n{l} hand'); x+=1
    A[0].set_xticks(range(4),T); A[0].axhline(0,c=SUB,lw=.8); A[0].set_ylabel('Contralateral − ipsilateral (dB)'); tag(A[0],'a','Lateralisation contrast'); grid(A[0]); h=h.set_index('Subject')
    for u,r in h.iterrows(): A[1].plot([0,1],[r.C3_dB,r.C4_dB],c='#9AA0A8',lw=1,zorder=1)
    strip(A[1],0,h.C3_dB,BL,w=0,s=28); strip(A[1],1,h.C4_dB,OR,w=0,s=28); A[1].set_xlim(-.4,1.4); A[1].set_xticks([0,1],['C3','C4']); A[1].axhline(0,c=SUB,lw=.8); A[1].set_ylabel('Right-hand beta change (dB)'); tag(A[1],'b','Right-hand beta at C3 and C4'); grid(A[1]); save(fig,'figS_exp11_points')
def s_original():
    d=rd('original_protocols_participants'); v=lambda e,c,co=None: d[(d.Experiment==e)&(d.Condition==c)&((d.Cohort==co)|(co is None))].Value.values
    fig=plt.figure(figsize=(178*MM,150*MM)); g1=fig.add_gridspec(1,2,left=.075,right=.99,top=.95,bottom=.60,wspace=.16,width_ratios=[1.35,1]); g2=fig.add_gridspec(1,3,left=.075,right=.99,top=.46,bottom=.08,wspace=.30)
    P=[(g1[0],'Exp3',['0-4.0 s','0-2.0 s','0.5-2.5 s','0.5-3.5 s','1.0-3.5 s'],[BL]*5,'China, five windows ($n$=25)','Balanced accuracy (%)'),(g1[1],'Exp5',['pre-cue','0.5-3.5 s','1.5-5.0 s'],[GR,BL,BL],'Netherlands, run 3 ($n$=55)',''),
       (g2[0],'Exp4',['CSP','FBCSP','K=2','Auto-K'],[RD,RD,BL,BL],'Austria ($n$=9)','Balanced accuracy (%)'),(g2[1],'Exp6',['Band power','CSP','FBCSP','TS-GC-EWD'],[GR,RD,RD,BL],'Germany IVa ($n$=5)','Accuracy (%)')]
    for l,(g,e,cs,co,t,y) in zip('abcd',P):
        a=fig.add_subplot(g); a.axhline(50,c=INK,lw=.9,ls=':',zorder=1); a.set_ylim(30,112); a.set_yticks(range(30,101,10)); grid(a); tag(a,l,t); a.set_ylabel(y)
        for k,(c,q) in enumerate(zip(cs,co)): strip(a,k,v(e,c),q)
        a.set_xticks(range(len(cs)),[{'K=2':'$K$=2','Auto-K':'Auto-$K$','Band power':'Band\npower','TS-GC-EWD':'TS-GC-\nEWD'}.get(c,c.replace('-','–') if c!='pre-cue' else c) for c in cs])
    a=fig.add_subplot(g2[2])
    for i,co in enumerate(C):
        for x,m,q in((-.2,'Mode 1',MG),(.2,'Mode 2',BL)): strip(a,i+x,v('Exp15',m,co),q,w=.13,s=8)
    a.set_xticks(range(4),['China','Austria','Germ.','Neth.']); grid(a); a.set_ylabel('Correlation $r$'); a.set_ylim(0,1.22); a.set_yticks([0,.5,1])
    for m,q in(('Mode 1',MG),('Mode 2',BL)): a.scatter([],[],c=q,s=16,label=m)
    a.legend(loc='upper center',ncol=2,handletextpad=.1); tag(a,'e','Stability of explanations'); save(fig,'figS_original_points')
ALL=dict(s_original=s_original,s_bridge=s_bridge,s_expo=s_expo,s_mont=s_mont,s_24=s_24,s_regions=s_regions,s_time=s_time,s_nl=s_nl,s_exp11=s_exp11,
         example=example,synth=synth,bench=bench,ablation=ablation,comp24=comp24,reliance=reliance,physio=physio,general=general,raw19=raw19)
if __name__=='__main__':
    for n in (sys.argv[1:] or ALL): ALL[n]()

import os,glob,json,sys,numpy as np,pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
S=os.environ.get('TSGCEWD_WORK','.'); O=S+r'\out'
def ci(d): d=np.asarray(d,float); d=d[np.isfinite(d)]; n=len(d); m=d.mean(); h=stats.t.ppf(.975,n-1)*d.std(ddof=1)/np.sqrt(n); return f'{m:+.2f} [{m-h:+.2f}, {m+h:+.2f}] n={n} p={stats.ttest_1samp(d,0).pvalue:.2g} pos/neg {int((d>1e-9).sum())}/{int((d<-1e-9).sum())}'
F=pd.concat([pd.read_csv(f) for f in glob.glob(O+r'\S*_X?_*.csv')]); subs=sorted(F.Subject.unique()); print('participants',len(subs)); miss={'S216','S229','S230'}
P=F.groupby(['Version','Method','Subject']).agg(BA=('BA','mean'),K=('K','mean'),fb=('Fallback','mean'),b1=('B1','median'),m1=('Mode1BA','mean'),m2=('Mode2BA','mean'),d1=('DropMode1','mean'),d2=('DropMode2','mean')).reset_index(); P.to_csv(S+r'\out_participants.csv',index=False)
B=P.pivot(index='Subject',columns=['Version','Method'],values='BA')
print('\nBA mean (28 | 25)'); 
for v in ('XB','XA'):
    for m in ['AutoK','FixedK2_Adaptive','CSP','FBCSP','MEMD','MVMD','MEWT','Fixed13','Fixed18','PSD_K2']:
        if (v,m) in B: b=B[(v,m)].dropna(); print(f'  {v} {m:17s} {b.mean():.2f} (n={len(b)}) | {b[~b.index.isin(miss)].mean():.2f}')
print('\nOffsetFirst: TS minus comparator')
for m,a in [('CSP','AutoK'),('FBCSP','AutoK'),('CSP','FixedK2_Adaptive'),('MEMD','FixedK2_Adaptive'),('MVMD','FixedK2_Adaptive'),('MEWT','FixedK2_Adaptive'),('Fixed13','FixedK2_Adaptive'),('Fixed18','FixedK2_Adaptive'),('PSD_K2','FixedK2_Adaptive'),('FixedK2_Adaptive','AutoK')]:
    if ('XB',m) in B: print(f'  {a} - {m}:',ci((B[('XB',a)]-B[('XB',m)]).dropna()))
print('\nOrder effect: OffsetFirst - ResampleFirst')
for m in ['AutoK','FixedK2_Adaptive','CSP','FBCSP','MEWT','Fixed13','Fixed18','PSD_K2']: print('  ',m,ci((B[('XB',m)]-B[('XA',m)]).dropna()))
print('\nFallback / boundary'); G=F[F.Method.isin(['AutoK','FixedK2_Adaptive'])]
for (v,m),g in G.groupby(['Version','Method']): p=g.groupby('Subject').Fallback.mean(); g25=g[~g.Subject.isin(miss)]; print(f'  {v} {m}: fallback {100*g.Fallback.mean():.1f}% ({int(g.Fallback.sum())}/{len(g)}); 25: {100*g25.Fallback.mean():.1f}%; all-fold {int((p==1).sum())}, none {int((p==0).sum())}, some {int(((p>0)&(p<1)).sum())}; median b1 {p.index.size and g.groupby("Subject").B1.median().median():.2f}; b1 fb {g[g.Fallback==1].B1.median():.2f} dd {g[g.Fallback==0].B1.median():.2f}; K=2 {100*(g.K==2).mean():.1f}%; sources {dict(g.Source.value_counts())}')
print('\nReliance'); 
for v in ('XB','XA'):
    for m in ('FixedK2_Adaptive','Fixed13'): q=P[(P.Version==v)&(P.Method==m)]; print(f'  {v} {m}: drop1 {q.d1.mean():.2f} drop2 {q.d2.mean():.2f} diff {ci(q.d1-q.d2)}; only1 {q.m1.mean():.2f} only2 {q.m2.mean():.2f} full {q.BA.mean():.2f}')
D=pd.concat([pd.read_csv(f) for f in glob.glob(O+r'\phys_*.csv')]); Q=pd.concat([pd.read_csv(f) for f in glob.glob(O+r'\part_*.csv')])
print('\nPhysiology')
for v in ('XB','XA'):
    e=D[(D.Version==v)]
    for band in ('Mu','Beta'):
        for lab,nm,sg in ((1,'left C4-C3',-1),(2,'right C3-C4',1)):
            g=e[(e.Band==band)&(e.Label==lab)&(e.Policy=='Adaptive')].groupby('Subject')[['Raw100','Native']].mean()*sg; print(f'  {v} {band} {nm}: native {ci(g.Native)} | 100 Hz {ci(g.Raw100)}')
    g=e[(e.Band=='Beta')&(e.Label==2)].groupby(['Policy','Subject'])[['Raw100','ModeContrast']].mean(); g['err']=(g.ModeContrast-g.Raw100).abs()
    for p in ['Adaptive','Fixed13','PSD_K2','Fixed18','MEWT']: print(f'     {p}: contrast {g.loc[p].ModeContrast.mean():+.3f} error {g.loc[p].err.mean():.4f}')
    for p in ['Fixed13','PSD_K2','Fixed18']: print('     err Adaptive -',p,ci(g.loc['Adaptive'].err-g.loc[p].err))
    c=Q[(Q.Version==v)&(Q.Band=='Mu')].groupby(['Policy','Subject']).PeakCapture.mean().unstack(0); print('     mu capture',c.dropna().mean().round(3).to_dict(),'n',len(c.dropna()))
    x=Q[(Q.Version==v)&(Q.Policy=='Adaptive')&(Q.Band=='Beta')].groupby('Subject').Excess24.mean(); print(f'     24-Hz excess {x.mean():.2f} dB, median {x.median():.2f}, max {x.max():.2f}')
    b=Q[(Q.Version==v)&(Q.Policy=='Adaptive')&(Q.Band=='Beta')].groupby('Subject').TestPeakHz.median(); print('     beta peak at 23.5-24.5 Hz:',int(b.between(23.5,24.5).sum()),'of',len(b))
J=pd.DataFrame([json.load(open(f)) for f in glob.glob(O+r'\origin_*.json')]); 
if len(J):
    for k in ('20','22','24','26','28'): r=J.rho.map(lambda d:d[k]); print(f'origin rho {k} Hz: median {r.median():.3f} range {r.min():.3f} to {r.max():.3f}')
    print('origin n',len(J),'cleaned',J.clean.sum(),'matched',J.matched.sum(),'labels ok',J.labelok.min(),'order kept',J.order.all(),'coh median %.3f (%.3f-%.3f)'%(J.coh.median(),J.coh.min(),J.coh.max()),'phase %.1f'%J.phase.median(),'DC median range %.0f-%.0f'%(J.dc.min(),J.dc.max()),'amp clean/sim %.2f %.2f'%(J.med_clean.median(),J.med_sim.median())); print(J[['sid','clean','raw','matched','labelok','order','medr']].query('matched<clean').to_string())
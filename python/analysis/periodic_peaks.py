from common import *
m=load('z015','PARTITION_METRICS.csv'); an=load('z015','ANCHOR_SUPPORT.csv'); pk=load('z015','PEAKS.csv')
print(m.shape,m.Stratum.unique(),m.Region.unique(),m.Policy.unique(),pk.ThresholdDB.unique())
pk['Detected']=pk.Detected.astype(float)
x=pk[(pk.Split.astype(str).str.lower().str.contains('test|held'))&(pk.Region==m.Region.unique()[0])]
print(pk.Split.unique(), pk.Stratum.unique())
a=pk[pk.Stratum.astype(str).str.lower().str.contains('all')]
print(a.groupby(['ThresholdDB','Band','Dataset','Region','Split']).Detected.mean().unstack(['Dataset']).to_string())
M=m[m.Stratum.astype(str).str.lower().str.contains('all')]
pr=M.groupby(['Band','Region','Dataset','Policy','Subject'])[['HeldOutPeakCapture','HeldOutBandCapture','PeakSplitFraction','BandSplitFraction']].mean().reset_index(); pr.to_pickle(W+'/r05_p.pkl')
R=[r for r in m.Region.unique() if 'C3' in r and 'C4' in r][0]; print('primary region',R)
z=pr[pr.Region==R]; print(z.groupby(['Band','Dataset','Policy'])[['HeldOutPeakCapture','HeldOutBandCapture','PeakSplitFraction']].agg(['mean','count']).to_string())
rows=[]
for (b,ds),h in list(z.groupby(['Band','Dataset']))+[((b,'ALL'),h) for b,h in z.groupby('Band')]:
    u=h.pivot_table(index=['Dataset','Subject'],columns='Policy',values='HeldOutPeakCapture')
    for c in u.columns:
        if c!='FixedK2_Adaptive' and c!='AutoK':
            r=paired((u['FixedK2_Adaptive']-u[c]).dropna()) if (u['FixedK2_Adaptive']-u[c]).notna().sum()>2 else None
            if r: r.update(band=b,ds=ds,c=c); rows.append(r)
print(pd.DataFrame(rows)[['band','ds','c','n','mean','lo','hi','p','win','tie','loss']].to_string(index=False))
A=an[an.Stratum.astype(str).str.lower().str.contains('all')&(an.Region==R)&an.Policy.isin(['AutoK','FixedK2_Adaptive'])]
A=A.assign(ev=A.Evaluable.astype(float),su=A.Supported.astype(float))
print(A.groupby(['Policy','Dataset','Fallback']).agg(n=('ev','size'),ev=('ev','sum'),sup=('su','sum')))
e=A[A.ev==1]; print((e.groupby(['Policy','Dataset','Subject']).su.mean().groupby(level=[0,1]).agg(['mean','count'])))
print(e.groupby(['Policy','Dataset'])[['ExcessDB']].describe())
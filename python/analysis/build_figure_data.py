# Builds one tidy CSV per figure from the archived result files. Run once; make_figures.py reads only the CSVs.
from common import *
import re,warnings; warnings.filterwarnings('ignore')
O=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','results','figure_data'); R=glob.glob(W+'/z029*/*/02_Research_Evidence/Results_and_Data')[0]
def orig(h): return pd.read_csv(glob.glob(R+'/'+h+'*')[0])
def out(d,n): d.to_csv(f'{O}/{n}.csv',index=False); print(n,d.shape)
N={'Chinese':'China','IV2a':'Austria','IVa':'Germany IVa','Netherlands':'Netherlands'}
num=lambda t:[float(x) for x in re.findall(r'[\d.]+',str(t))]
# synthetic independent trials
t=pd.read_csv(glob.glob(tag('z016')+'/**/NATIVE_TRIAL_RESULTS.csv',recursive=True)[0]); c=['ExactK','LegacyIFRMSE','LegacyModeMixing','LegacyMatchedCorr','SourceCorrAll','LegacySpectralLeakage','BoundaryErrorHz','ComputeSeconds']
out(t.groupby(['Method','Scenario','Seed'])[c].mean().reset_index(),'synthetic_runs')
b=pd.read_csv(glob.glob(tag('z016')+'/**/BRIDGE_CASE_RESULTS.csv',recursive=True)[0]); out(b[['Scenario','Seed','Method','TrueK','EstimatedK','ExactK','Fallback','SourceCorrAll']],'bridge_runs')
# benchmark
m=pd.read_pickle(W+'/bench.pkl').reset_index(drop=True).rename(columns={'CSP_8_30':'CSP','FBCSP_9bands':'FBCSP','E_MEMD_FixedK2':'MEMD','E_MVMD_FixedK2':'MVMD','E_MEWT_MeanSpectrum_AdaptedK2':'MEWT'}); m=m[[c for c in m if not c.startswith(('TSG','E_','EWD'))]]; m['Dataset']=m.Dataset.map(N); out(m,'benchmark_participants')
# diagnostics
d=load('z021','diagnostics.csv'); a=d[d.Method.isin(['AutoK','FixedK2_Adaptive'])].copy(); a['b1']=a.BoundariesHz.map(lambda s:num(s)[1]); a['Dataset']=a.Dataset.map(N); out(a[['Dataset','Subject','Method','Repeat','Fold','Ksignal','Fallback','BoundarySource','b1','AfterQualityCount']],'partition_folds')
fb=d.groupby(['Dataset','Method']).Fallback.mean().mul(100).reset_index(); fb['Dataset']=fb.Dataset.map(N); out(fb,'fallback_by_variant')
# evidence curves per participant
ev=load('z021','baseline_evidence.csv'); q=ev.groupby(['Dataset','Subject','FrequencyHz'])[['Pn','Kn','Sn','Q']].mean().reset_index(); q['Dataset']=q.Dataset.map(N); out(q,'evidence_participants')
sp=pd.read_pickle(W+'/spec.pkl'); sp=sp[sp.Region=='MotorC3C4'].copy(); sp['Dataset']=sp.Dataset.map(N); out(sp,'irasa_participants')
br=pd.concat([pd.read_csv(x) for x in glob.glob(W+'/bridge_*.csv')]); r=br.groupby(['Dataset','Subject','Bridge']).agg(Fallback=('Fallback','mean'),K2=('K',lambda x:(x==2).mean()),b1=('b1','median')).reset_index(); r['Dataset']=r.Dataset.map(N); out(r,'bridging_participants')
# examples: data-driven K=2 and fallback
u=d[(d.Method=='AutoK')&(d.Ksignal==2)].copy(); u['b1']=u.BoundariesHz.map(lambda s:num(s)[1])
for ds,fbk in [('IV2a',0),('Chinese',1)]:
    z=u[(u.Dataset==ds)&(u.Fallback==fbk)]; print(ds,z.groupby('Subject').b1.agg(['size','median']).T.to_string())
# reliance
g=orig('0ac4b8e5324e'); pm=orig('d243c4df3aea').pivot_table(index=['Dataset','Subject'],columns='ModePermuted',values='mean_DropBAmean').add_prefix('perm').reset_index(); g=g.merge(pm,on=['Dataset','Subject']); g['Dataset']=g.Dataset.map(N); out(g,'reliance_participants')
h=orig('43e79ab7bc3c'); h['Dataset']=h.Dataset.map(N); out(h,'policy_participants')
# physiology
p=pd.read_pickle(W+'/r04_g.pkl'); print(p.Label.unique(),p.RecordingStratum.unique(),p.Policy.unique()); p['Dataset']=p.Dataset.map(N); out(p,'physiology_participants')
z=pd.read_pickle(W+'/r05_p.pkl'); z=z[z.Region=='MotorC3C4'].copy(); z['Dataset']=z.Dataset.map(N); out(z,'peak_capture_participants')
pk=load('z015','PEAKS.csv'); k=pk[(pk.Stratum=='All')&(pk.ThresholdDB==2)&(pk.Split=='Train')&(pk.Detected.astype(float)==1)].groupby(['Dataset','Subject','Region','Band'])[['PeakHz','ExcessDB','HalfProminenceWidthHz']].median().reset_index(); k['Dataset']=k.Dataset.map(N); out(k,'peaks_participants')
an=load('z015','ANCHOR_SUPPORT.csv'); an=an[(an.Stratum=='All')&(an.Region=='MotorC3C4')&(an.Evaluable.astype(float)==1)]; an=an[['Dataset','Subject','Fold','Policy','Fallback','AnchorHz','ExcessDB','Supported']]; an['Dataset']=an.Dataset.map(N); out(an,'anchors')
# generalisation
s=orig('25e1f342d275'); out(s,'session_participants'); out(orig('7a15e3e4ca8e'),'loro_participants'); x=orig('18e4196b0618'); print(x.Direction.unique(),x.Method.unique(),x.groupby(['Direction','Method']).size()); out(x,'transfer_participants')
# montage, timing, runs
v=pd.read_pickle(W+'/r03_p.pkl').reset_index(); v['Dataset']=v.Dataset.map(N); out(v,'montage_participants')
y=pd.read_pickle(W+'/r06c.pkl').reset_index(); y['Dataset']=y.Dataset.map(N); out(y,'timing_participants_ms'); out(pd.read_pickle(W+'/r06b.pkl'),'nl_windows_participants')
i=orig('798193377d34'); out(i,'exp11_participants')
sens=pd.read_csv(glob.glob(tag('z016')+'/**/SENSITIVITY_RESULTS.csv',recursive=True)[0]); print(sens.columns.tolist(),sens.Method.unique(),sens.Block.unique() if 'Block' in sens else ''); out(sens.groupby(['Block','AlphaPower','BetaConcentration','GammaStability'])[['ExactK','SourceCorrAll','LegacyMatchedCorr','LegacyIFRMSE','Fallback']].mean().reset_index(),'exponent_sensitivity')

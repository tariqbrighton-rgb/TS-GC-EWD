from common import *
import warnings; warnings.filterwarnings('ignore')
R=tag('z014')
c=pd.concat([pd.read_csv(x) for x in glob.glob(R+'/R06C/*/archive_checks.csv')]); print('checks',c.Pass.sum(),len(c))
tr=pd.concat([pd.read_csv(x) for x in glob.glob(R+'/R06C/*/training_timing.csv')]); inf=pd.concat([pd.read_csv(x) for x in glob.glob(R+'/R06C/*/inference_timing.csv')])
tr['fitTotal']=tr.TrainPreprocessSeconds+tr.TrainModelWallSeconds; inf['tot']=inf.EpochPreprocessSeconds+inf.InferenceModelWallSeconds
k=['Dataset','Subject','Method']
T=tr.groupby(k)[['NTrain','BoundaryFitSeconds','TrainTransformSeconds','CSPFitFeatureSeconds','ClassifierFitSeconds','TrainModelWallSeconds','TrainPreprocessSeconds','fitTotal']].median(); I=inf.groupby(k)[['EpochPreprocessSeconds','TransformSeconds','FeatureSeconds','ClassifierPredictSeconds','InferenceModelWallSeconds','tot']].median()
X=T.join(I)*1000; X['NTrain']/=1000; X.to_pickle(W+'/r06c.pkl')
print('median over 94 participants, ms'); print(X.groupby('Method').median().T); print(X.groupby(['Dataset','Method'])[['TrainModelWallSeconds','InferenceModelWallSeconds','tot','NTrain']].median())
for q in ['TrainModelWallSeconds','fitTotal','InferenceModelWallSeconds','tot']:
    u=X[q].unstack('Method')
    for a in ['AutoK','FixedK2_Adaptive']:
        for m in u.columns:
            if m!=a: r=u[a]/u[m]; print(f"{q:28s} {a}/{m:18s} median {r.median():.2f} IQR {r.quantile(.25):.2f}-{r.quantile(.75):.2f}")
me=[]
for t,n in [('z013','MEMD'),('z023','MVMD')]:
    fs=glob.glob(tag(t)+'/*/*/trial_decomposition_times.csv'); x=pd.concat([pd.read_csv(p).assign(Mon=os.path.basename(os.path.dirname(p))) for p in fs]); print(n,list(x.columns),len(x)); c=[z for z in x.columns if 'econd' in z][0]; print(x.groupby(['Dataset','Mon'])[c].describe())
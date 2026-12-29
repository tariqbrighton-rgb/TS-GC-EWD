function out=RUN_JNE_R06(mode,rawRoot)
% JNE-112085 R06 v1.0: no repeat of completed R01-R05 experiments.
% RUN_JNE_R06('pilot') -> verify small pilot before full.
% RUN_JNE_R06('full') -> resume the same validated participant units.
% RUN_JNE_R06('inventory',rawRoot) -> read-only Chinese source discovery.
% RUN_JNE_R06('raw',rawRoot) -> optional independent raw subset sensitivity;
% requires confirmed source-file manifest (see SCIENTIFIC_PROTOCOL.md).
if nargin<1||isempty(mode),mode='pilot';end
if nargin<2,rawRoot='';end
mode=lower(char(mode));assert(ismember(mode,{'pilot','full','inventory','raw'}),'Invalid R06 mode');
release='R06_v1_0';root=fileparts(mfilename('fullpath'));cfg=EXPERIMENT_B_CONFIG();
base=getenv('TSGCEWD_DATA');assert(~isempty(base),'Set TSGCEWD_DATA to the data folder (docs/03_data.md)');
harm=base;
if isfolder(harm)
 cfg.paths.Chinese=fullfile(harm,'Chinese_Data');cfg.paths.IVa=fullfile(harm,'IVa_Data');
 cfg.paths.IV2a=fullfile(harm,'IV2a_Data','EEG_BCI_IV_2a');cfg.paths.IV2aLabels=fullfile(harm,'IV2a_Data','true_labels');
 cfg.paths.Netherlands=fullfile(harm,'Netherlands_Data');
 cfg.paths.BioSig=fullfile(base,'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit');
end
cfg.EfixedK=2;cfg.EpeakSeparationHz=4;out=fullfile(root,'R06_RESULTS');
if ~isfolder(out),mkdir(out);end
for task={'R06A','R06B','R06C'},if ~isfolder(fullfile(out,task{1})),mkdir(fullfile(out,task{1}));end,end
lock=fullfile(out,'RELEASE.txt');if isfile(lock),assert(strcmp(strtrim(fileread(lock)),release),'Existing results have different release; preserve and use new folder');else,R06_note(lock,release);end
assert(startsWith(which('datestr'),matlabroot,'IgnoreCase',true),'Restore MATLAB path: datestr shadowed');
logfile=fullfile(out,['RUN_' upper(mode) '_' datestr(now,'yyyymmdd_HHMMSS') '.txt']);diary(logfile);c=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('R06 %s | %s | %s\n',mode,version,computer);
S=R03_readSubjects(fullfile(root,'SUBJECTS.csv'));assert(height(S)==94&&numel(unique(S.Dataset+"_"+S.Subject))==94,'Subject manifest incomplete');
try
 if ismember(mode,{'inventory','raw'})
  R06_inventory(root,out,cfg,S,base,rawRoot);
  if strcmp(mode,'raw'),R06_raw(root,out,cfg,rawRoot,release);end
  fprintf('Upload ZIP of %s\n',out);return
 end
 assert(startsWith(which('datestr'),matlabroot,'IgnoreCase',true),'Restore MATLAB path: datestr shadowed');
 for p={'Chinese','IVa','IV2a','IV2aLabels','Netherlands','BioSig'},assert(isfolder(cfg.paths.(p{1})),'Missing dataset/dependency: %s',cfg.paths.(p{1}));end
 B_setupBioSig(cfg);assert(~isempty(which('fitclinear'))&&~isempty(which('resample'))&&~isempty(which('edfread')),'Required MATLAB functions missing');
 save(fullfile(out,'LOCKED_CONFIG.mat'),'cfg','release');
 env=sprintf('%s\n%s\n%s\nThreads=%d',version,computer,getenv('PROCESSOR_IDENTIFIER'),maxNumCompThreads);
 ef=fullfile(out,'ENVIRONMENT.txt');if isfile(ef),assert(strcmp(strtrim(fileread(ef)),strtrim(env)),'Timing environment changed; preserve results and use separate copy');else,R06_note(ef,env);end
 if ~isfile(fullfile(out,'R06A','RAW_AUDIT_STATUS.txt'))||~isempty(rawRoot),R06_inventory(root,out,cfg,S,base,rawRoot);end
 if ~isfile(fullfile(out,'SELFTEST_PASS.txt')),R06_selftest(cfg,out);end
 if strcmp(mode,'full'),assert(isfile(fullfile(out,'PILOT_SUCCESS.txt')),'Complete and review pilot first');end
 % First run timing on fixed archived folds; exact prediction replay gate.
 if strcmp(mode,'pilot'),sel=(S.Dataset=="Chinese"&ismember(S.Subject,["S201","S202"]))|(S.Dataset=="IV2a"&S.Subject=="A01")|(S.Dataset=="IVa"&S.Subject=="aa")|(S.Dataset=="Netherlands"&S.Subject=="1");else,sel=true(height(S),1);end
 Q=S(sel,:);for i=1:height(Q)
  ds=char(Q.Dataset(i));sid=char(Q.Subject(i));name=[ds '_' sid];target=fullfile(out,'R06C',name);
  if R06_done(target,release,{'training_timing.csv','inference_timing.csv','archive_checks.csv'}),fprintf('Reuse completed timing %s\n',name);continue;end
  fprintf('\nTiming %s (%d/%d)\n',name,i,height(Q));R06_timing(root,target,cfg,ds,sid);R06_note(fullfile(target,'DONE.txt'),release);
 end
 N=S(S.Dataset=="Netherlands",:);if strcmp(mode,'pilot'),N=N(ismember(N.Subject,["1","2"]),:);end
 for i=1:height(N)
  sid=char(N.Subject(i));name=['Netherlands_' sid];target=fullfile(out,'R06B',name);
  if R06_done(target,release,{'folds.csv','predictions.csv','split_manifest.csv','trial_mask.csv','window_qc.csv','run_transfer_timing.csv'}),fprintf('Reuse completed feedback %s\n',name);continue;end
  fprintf('\nFeedback %s (%d/%d)\n',name,i,height(N));R06_feedback(root,target,cfg,sid);R06_note(fullfile(target,'DONE.txt'),release);
 end
 R06_note(fullfile(out,[upper(mode) '_SUCCESS.txt']),sprintf('%s\nTiming %d participants; feedback %d participants. Chinese inventory is not raw reprocessing: inspect R06A.\n',release,height(Q),height(N)));
 fprintf('\nR06 %s finished. Upload ZIP of: %s\n',mode,out);
catch ME
 R06_note(fullfile(out,['FAILURE_' upper(mode) '.txt']),getReport(ME,'extended','hyperlinks','off'));fprintf(2,'Stopped safely. Preserve %s\n',out);rethrow(ME);
end
end

function tf=R06_done(folder,release,files)
tf=false;f=fullfile(folder,'DONE.txt');if ~isfile(f),return;end
assert(strcmp(strtrim(fileread(f)),release),'Checkpoint release mismatch: %s',folder);
for j=1:numel(files),assert(isfile(fullfile(folder,files{j})),'Incomplete checkpoint %s',folder);end
tf=true;
end
function R06_note(path,txt)
fid=fopen([path '.partial'],'w');assert(fid>=0,'Cannot write %s',path);fprintf(fid,'%s\n',txt);fclose(fid);movefile([path '.partial'],path,'f');
end
function R06_prepare(folder)
if ~isfolder(folder),mkdir(folder);end
assert(~isfile(fullfile(folder,'DONE.txt')),'Refuse to overwrite completed result');
end
function R06_table(rows,names,file)
assert(size(rows,2)==numel(names),'Output schema width mismatch');B_writeComplete(cell2table(rows,'VariableNames',names),file);
end
function [raw,y,fs,T,A]=R06_archived(root,cfg,ds,sid)
[raw,y,fs,T,labels]=R03_load(cfg,ds,sid);ix=B_findCommon(labels,cfg.commonChannels,[ds ' ' sid]);raw=raw(:,ix,:);y=double(y(:));
ref=fullfile(root,'references',[ds '_' sid]);T0=readtable(fullfile(ref,'included_trials.csv'),'TextType','string');
assert(isequal(T.Properties.VariableNames,T0.Properties.VariableNames)&&height(T)==height(T0),'Archived trial table shape changed');
for i=1:width(T),k=T.Properties.VariableNames{i};assert(isequal(string(T.(k)),string(T0.(k))),'Archived trial identity mismatch %s',k);end
A=readtable(fullfile(ref,'fold_assignments.csv'),'TextType','string');A=sortrows(A(A.Repeat==1,:),'TrialIndex');assert(isequal(A.TrialIndex(:),(1:numel(y))')&&isequal(A.Label(:),y),'Archive label alignment mismatch');
end

function R06_timing(root,target,cfg,ds,sid)
R06_prepare(target);[raw,y,fs,T,A]=R06_archived(root,cfg,ds,sid);tr=find(A.Fold~=1);te=find(A.Fold==1);assert(numel(unique(y(tr)))==2&&numel(unique(y(te)))==2,'Invalid archived split');
P0=readtable(fullfile(root,'references',[ds '_' sid],'predictions.csv'),'TextType','string');F0=readtable(fullfile(root,'references',[ds '_' sid],'folds.csv'),'TextType','string');
methods={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','PSD_K2','MEWT'};trainRows=cell(0,14);predRows=cell(0,13);checkRows=cell(0,9);
% Exact warm-up then three independent timing measurements on fixed training data.
[Xtr,~,~]=B_commonPreprocess(raw(tr,:,:),y(tr),fs,T(tr,:),cfg);[Xte,~,~]=B_commonPreprocess(raw(te,:,:),y(te),fs,T(te,:),cfg);
for m=1:numel(methods)
 method=methods{m};[model,~]=R06_fit(Xtr,y(tr),cfg,method);[yp,~,~]=R06_predict(model,Xte,cfg);
 ref=sortrows(P0(string(P0.Method)==method&P0.Repeat==1&P0.Fold==1,:),'TrialIndex');f=F0(string(F0.Method)==method&F0.Repeat==1&F0.Fold==1,:);
 assert(height(ref)==numel(te)&&height(f)==1&&isequal(ref.TrialIndex(:),te)&&isequal(ref.TrueLabel(:),y(te)),'Missing reference predictions');
 ba=100*balancedAccuracy(y(te),yp);delta=ba-f.BalancedAccuracyPercent;pm=nnz(ref.PredictedLabel(:)~=yp(:));assert(pm==0&&abs(delta)<1e-8,'Archived timing replay mismatch: %s %s %s',ds,sid,method);
 % Check the single-epoch inference path against batch and archive before timing.
 for j=1:numel(te),[p,~,~]=R06_predict(model,Xte(j,:,:),cfg);assert(p==yp(j),'Single trial inference mismatch');end
 for rep=1:3
  t=tic;[Xtr,~,~]=B_commonPreprocess(raw(tr,:,:),y(tr),fs,T(tr,:),cfg);prep=toc(t);
  t=tic;[model,d]=R06_fit(Xtr,y(tr),cfg,method);wall=toc(t);
  trainRows(end+1,:)={ds,sid,method,rep,numel(tr),numel(te),model.K,model.Fallback,prep,d(1),d(2),d(3),d(4),wall}; %#ok<AGROW>
  for j=1:numel(te)
   i=te(j);t=tic;[xx,~,~]=B_commonPreprocess(raw(i,:,:),y(i),fs,T(i,:),cfg);pre=toc(t);
   t=tic;[yh,sc,s]=R06_predict(model,xx,cfg);ww=toc(t);
   assert(yh==ref.PredictedLabel(j),'Timed single-trial prediction differs from archive');
   predRows(end+1,:)={ds,sid,method,rep,i,y(i),yh,sc,pre,s(1),s(2),s(3),ww}; %#ok<AGROW>
  end
 end
 checkRows(end+1,:)={ds,sid,method,1,1,numel(te),delta,pm,true}; %#ok<AGROW>
 fprintf('  %s replay matched; calibration and inference measured\n',method);
end
R06_table(trainRows,{'Dataset','Subject','Method','TimingRepeat','NTrain','NTest','Ksignal','Fallback','TrainPreprocessSeconds','BoundaryFitSeconds','TrainTransformSeconds','CSPFitFeatureSeconds','ClassifierFitSeconds','TrainModelWallSeconds'},fullfile(target,'training_timing.csv'));
R06_table(predRows,{'Dataset','Subject','Method','TimingRepeat','ArchivedTrialIndex','TrueLabel','PredictedLabel','Score','EpochPreprocessSeconds','TransformSeconds','FeatureSeconds','ClassifierPredictSeconds','InferenceModelWallSeconds'},fullfile(target,'inference_timing.csv'));
R06_table(checkRows,{'Dataset','Subject','Method','Repeat','Fold','NTest','BADelta','PredictionMismatches','Pass'},fullfile(target,'archive_checks.csv'));
end

function [m,d]=R06_fit(X,y,cfg,method)
% Split the original pipeline into explicit train-only fit and frozen prediction.
assert(numel(unique(y))==2,'Training fold lacks class');m=struct('Method',method,'K',NaN,'Fallback',NaN,'Boundaries',[],'Anchors',[],'Bands',[],'W',{{}});d=zeros(1,4);F=[];
if ismember(method,{'CSP','FBCSP'})
 if strcmp(method,'CSP'),m.Bands=cfg.standardCSPBandHz;else,m.Bands=cfg.fbcspBandsHz;end
 for k=1:size(m.Bands,1)
  t=tic;Xt=bandpassEpochs(X,cfg.fs,m.Bands(k,:));d(2)=d(2)+toc(t);
  t=tic;c=trainCSP(Xt,y,cfg.cspPairs,cfg.cspReg);m.W{k}=c.W;F=[F extractCSPFeatures(Xt,c.W)];d(3)=d(3)+toc(t); %#ok<AGROW>
 end
else
 t=tic;local=cfg;
 switch method
  case {'AutoK','FixedK2_Adaptive'}
   if strcmp(method,'FixedK2_Adaptive'),local.K_signal_range=2;end
   b=learnTSGCEWDModel(X,cfg.fs,local);m.Boundaries=b.boundariesHz;m.Anchors=b.peakAnchorsHz;m.K=b.Ksignal;m.Fallback=double(b.fallbackUsed);
  case 'Fixed13',m.K=2;m.Boundaries=[0 13 cfg.residualCutoffHz cfg.fs/2];
  case 'Fixed18',m.K=2;m.Boundaries=[0 18 cfg.residualCutoffHz cfg.fs/2];
  case 'PSD_K2',m.K=2;[m.Boundaries,m.Fallback]=C_psdQuantileBoundaries(X,cfg.fs,2,cfg);
  case 'MEWT',m.K=2;[m.Boundaries,m.Fallback,m.Anchors]=E_mewtMeanSpectrumBoundaries(X,cfg);
  otherwise,error('Unknown method %s',method);
 end
 d(1)=toc(t);assert(numel(m.Boundaries)==m.K+2&&all(diff(m.Boundaries)>0),'Invalid partition');
 t=tic;Mt=applyTSGCEWDFilterBank(X,cfg.fs,m.Boundaries);d(2)=toc(t);
 t=tic;for k=1:m.K
  Xt=Mt(:,:,:,k);c=trainCSP(Xt,y,cfg.cspPairs,cfg.cspReg);m.W{k}=c.W;F=[F extractCSPFeatures(Xt,c.W)]; %#ok<AGROW>
 end;d(3)=toc(t);
end
% Exact original train-only feature screening, scaling and ridge logistic.
t=tic;m.NRaw=size(F,2);m.Good=all(isfinite(F),1)&std(F,0,1)>1e-10;F=F(:,m.Good);assert(~isempty(F),'No finite variable training features');
[F,m.Mu,m.Sigma]=zscoreTrain(F);if cfg.useFeatureSelection,m.Selected=rankFeaturesTstat(F,y,cfg.maxSelectedFeatures);else,m.Selected=1:size(F,2);end
m.Clf=fitclinear(F(:,m.Selected),y(:),'Learner','logistic','Regularization','ridge','ClassNames',[1;2],'Lambda',cfg.ridgeLambda);d(4)=toc(t);
end
function [yp,sc,d]=R06_predict(m,X,cfg)
d=zeros(1,3);F=[];
if ~isempty(m.Bands)
 for k=1:size(m.Bands,1)
  t=tic;Xe=bandpassEpochs(X,cfg.fs,m.Bands(k,:));d(1)=d(1)+toc(t);
  t=tic;F=[F extractCSPFeatures(Xe,m.W{k})];d(2)=d(2)+toc(t); %#ok<AGROW>
 end
else
 t=tic;M=applyTSGCEWDFilterBank(X,cfg.fs,m.Boundaries);d(1)=toc(t);
 t=tic;for k=1:m.K,F=[F extractCSPFeatures(M(:,:,:,k),m.W{k})];end;d(2)=toc(t); %#ok<AGROW>
end
t=tic;assert(size(F,2)==m.NRaw,'Frozen feature width mismatch');F=F(:,m.Good);bad=~isfinite(F);if any(bad(:)),v=repmat(m.Mu,size(F,1),1);F(bad)=v(bad);end
F=zscoreApply(F,m.Mu,m.Sigma);[yp,s]=predict(m.Clf,F(:,m.Selected));yp=double(yp(:));sc=extractPositiveClassScore(s,yp);d(3)=toc(t);
end

function R06_feedback(root,target,cfg,sid)
R06_prepare(target);lc=cfg;lc.dataDir=cfg.paths.Netherlands;lc.nEEG=16;lc.fsExpected=250;lc.epochStartSec=0;lc.epochEndSec=3.5;
[runs,qc]=loadNetherlandsSubject(str2double(sid),lc);[X,y,I]=combineSelectedRuns(runs,0:3);X=X(:,cfg.commonIndexNL,:);y=double(y(:));
T0=readtable(fullfile(root,'references',['Netherlands_' sid],'included_trials.csv'),'TextType','string');
assert(numel(unique(I.GlobalTrial))==numel(y)&&numel(unique(T0.GlobalTrial))==height(T0),'Duplicate trial IDs');
[keep,loc]=ismember(T0.GlobalTrial,I.GlobalTrial);ids=T0.GlobalTrial(keep);loc=loc(keep);assert(isequal(y(loc),T0.OriginalLabel(keep))&&isequal(I.Run(loc),T0.Run(keep)),'Feedback trial identity/label mismatch');
% Same complete context and archived trial set for all three windows; exclusions reported.
X=X(loc,:,:);y=y(loc);T=T0(keep,:);assert(all(isfinite(X(:))),'Invalid retained context');
B_writeComplete(table(T0.GlobalTrial,T0.Run,T0.OriginalLabel,keep,'VariableNames',{'GlobalTrial','Run','Label','PairedKeep'}),fullfile(target,'trial_mask.csv'));
R06_table(qc,{'Subject','Run','OriginalTrial','GlobalTrial','Label','CueSample0','Status','NonfiniteSamples','CrossedEdge'},fullfile(target,'window_qc.csv'));
% Pre-feedback vs feedback equal-duration windows; no sample at or after 1.25 s in early window.
w=[.5 3.5;0 1.2;1.3 2.5];wn={'Original3s','Early1p2s','Late1p2s'};methods={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','Fixed18','PSD_K2','MEWT'};
fold=zeros(numel(y),1);for r=0:3,ix=find(T.Run==r);fold(ix)=R06_folds(y(ix),42+r);end
B_writeComplete(table(ids,T.Run,y,fold,'VariableNames',{'GlobalTrial','Run','Label','WithinRunFold'}),fullfile(target,'split_manifest.csv'));
F=cell(0,15);P=cell(0,10);R=cell(0,13);
for wi=1:3
 cc=cfg;cc.epochSec=w(wi,:);ii=(round(w(wi,1)*250)+1):round(w(wi,2)*250);[Z,~,~]=B_commonPreprocess(X(:,:,ii),y,250,T,cc);
 for r=0:3
  for k=1:5,tr=find(T.Run==r&fold~=k);te=find(T.Run==r&fold==k);
   [f,p]=R06_score(Z,y,ids,tr,te,cc,methods,sid,wn{wi},'WithinRun',r,r,k);F=[F;f];P=[P;p]; %#ok<AGROW>
  end
 end
 % Calibration->each feedback run; previous feedback->next feedback run.
 % Equal number of source runs. Report exact retained counts, not causal feedback effect.
 pairs=[0 1;0 2;0 3;1 2;2 3];for j=1:size(pairs,1)
  a=pairs(j,1);b=pairs(j,2);tr=find(T.Run==a);te=find(T.Run==b);
  [f,p,timing]=R06_score(Z,y,ids,tr,te,cc,methods,sid,wn{wi},'RunTransfer',a,b,0);F=[F;f];P=[P;p];R=[R;timing]; %#ok<AGROW>
 end
 fprintf('  completed %s, %d paired trials\n',wn{wi},numel(y));
end
assert(size(F,1)==3*(4*5+5)*numel(methods),'Incomplete feedback fold records');
R06_table(R,{'Subject','Window','TrainRun','TestRun','Method','NTrain','NTest','BoundaryFitSeconds','TrainTransformSeconds','CSPFitFeatureSeconds','ClassifierFitSeconds','TrainModelWallSeconds','TestBatchModelWallSeconds'},fullfile(target,'run_transfer_timing.csv'));
R06_table(P,{'Subject','Window','Protocol','TrainRun','TestRun','Fold','Method','TrialID','TrueLabel','PredictedLabel'},fullfile(target,'predictions.csv'));
R06_table(F,{'Subject','Window','Protocol','TrainRun','TestRun','Fold','Method','NTrain','NTest','BalancedAccuracyPercent','AccuracyPercent','Ksignal','Fallback','BoundariesHz','NFeatures'},fullfile(target,'folds.csv'));
end
function fold=R06_folds(y,seed)
% Stratify within class, deterministic seed; same assignments for all methods/windows.
fold=zeros(numel(y),1);rs=RandStream('mt19937ar','Seed',seed);for c=1:2
 ii=find(y==c);assert(numel(ii)>=5,'Fewer than five trials in a class; do not fabricate CV');ii=ii(randperm(rs,numel(ii)));fold(ii)=mod(0:numel(ii)-1,5)+1;end
end
function [F,P,R]=R06_score(X,y,ids,tr,te,cfg,methods,sid,win,protocol,a,b,k)
assert(isempty(intersect(tr,te))&&numel(unique(y(tr)))==2&&numel(unique(y(te)))==2,'Invalid training/test split');F=cell(0,15);P=cell(0,10);R=cell(0,13);
for j=1:numel(methods)
 method=methods{j};t=tic;[m,d]=R06_fit(X(tr,:,:),y(tr),cfg,method);trainWall=toc(t);t=tic;[yh,~,~]=R06_predict(m,X(te,:,:),cfg);testWall=toc(t);ba=100*balancedAccuracy(y(te),yh);acc=100*mean(y(te)==yh);
 R(end+1,:)={sid,win,a,b,method,numel(tr),numel(te),d(1),d(2),d(3),d(4),trainWall,testWall};
 F(end+1,:)={sid,win,protocol,a,b,k,method,numel(tr),numel(te),ba,acc,m.K,m.Fallback,mat2str(m.Boundaries,17),m.NRaw}; %#ok<AGROW>
 for i=1:numel(te),P(end+1,:)={sid,win,protocol,a,b,k,method,ids(te(i)),y(te(i)),yh(i)};end %#ok<AGROW>
end
end

function R06_inventory(root,out,cfg,S,base,rawRoot)
% Source audit, not certification of provider raw-to-clean preprocessing.
a=fullfile(out,'R06A');rows=cell(0,13);subjects=S.Subject(S.Dataset=="Chinese");
for n=201:230
 sid=sprintf('S%d',n);inPaper=ismember(string(sid),subjects);published=~ismember(n,[207 218]);file=fullfile(cfg.paths.Chinese,[sid '_MI_left_right_clean.mat']);present=isfile(file);N=NaN;nl=NaN;nr=NaN;fs=NaN;ch=NaN;t0=NaN;t1=NaN;match="NotApplicable";
 if present
  D=load(file,'y','fs','times_sec','chanlabels');assert(all(isfield(D,{'y','fs','times_sec','chanlabels'})),'Cleaned file metadata incomplete');yy=double(D.y(:));N=numel(yy);nl=nnz(yy==1);nr=nnz(yy==2);fs=double(D.fs(1));ch=numel(B_normalizeLabels(D.chanlabels));tt=double(D.times_sec(:));t0=min(tt);t1=max(tt);assert(numel(tt)>1&&max(abs(diff(tt)-1/fs))<1e-6,'Nonuniform time axis %s',sid);v=whos('-file',file,'X');assert(numel(v)==1&&numel(v.size)==3&&any(v.size==numel(tt))&&any(v.size==N)&&any(v.size==ch),'Clean tensor geometry mismatch %s',sid);
  if inPaper
   T=readtable(fullfile(root,'references',['Chinese_' sid],'included_trials.csv'),'TextType','string');ids=find(ismember(yy,[1 2]));assert(isequal(T.TrialID(:),ids)&&isequal(T.OriginalLabel(:),yy(ids)),'Archived Chinese trial metadata differs');match="ArchivedLabelsAndTrialIDsMatch";
  end
 end
 if ~published,reason="ExcludedByProvider_2025";elseif inPaper,reason="IncludedInSubmittedStudy";else,reason="AbsentFromSubmitted25_ReasonUnverified";end
 rows(end+1,:)={sid,published,inPaper,present,N,nl,nr,fs,ch,t0,t1,match,reason}; %#ok<AGROW>
end
R06_table(rows,{'Subject','PublishedCohort','SubmittedCohort','CleanFilePresent','NTrials','NLeft','NRight','FsHz','NChannels','TimeStartSec','TimeEndSec','ArchiveComparison','InclusionStatus'},fullfile(a,'CHINESE_COHORT_AUDIT.csv'));
% Limit automatic search to known Chinese data locations, not the whole disk.
allfiles=fileparts(fileparts(base));old=fullfile(allfiles,'ALL Till September','Final-July 2006','10th EEG Chinese');
roots={old,fullfile(base,'Raw'),fullfile(base,'Chinese_Raw'),fullfile(base,'Preprocessed'),fullfile(fileparts(cfg.paths.Chinese),'Raw'),fullfile(cfg.paths.Chinese,'Raw')};
if ~isempty(rawRoot),assert(isfolder(rawRoot),'Raw source search root does not exist');roots=[{char(rawRoot)},roots];end
roots=unique(roots,'stable');rr=cell(0,5);scan=cell(0,3);
for i=1:numel(roots)
 p=roots{i};if ~isfolder(p),scan(end+1,:)={p,false,0};continue;end %#ok<AGROW>
 fprintf('Chinese source inventory: %s\n',p);d=dir(fullfile(p,'**','*.set'));scan(end+1,:)={p,true,numel(d)}; %#ok<AGROW>
 for j=1:numel(d)
  fp=fullfile(d(j).folder,d(j).name);if contains(lower(d(j).name),'preica'),kind='ProviderPreprocessedCandidate';else,kind='RawOrOtherSetCandidate_Unverified';end
  sid=regexp(fp,'(?i)S2[0-9][0-9]','match');sid=unique(upper(string(sid)));if numel(sid)==1,subject=char(sid);else,subject='Unresolved';end
  rr(end+1,:)={fp,subject,kind,d(j).bytes,d(j).date}; %#ok<AGROW>
 end
end
if ~isempty(rr),[~,ix]=unique(string(rr(:,1)),'stable');rr=rr(ix,:);end
R06_table(scan,{'SearchRoot','Exists','SetFilesFound'},fullfile(a,'SOURCE_SEARCH_ROOTS.csv'));
R06_table(rr,{'SourceFile','SubjectCandidate','SourceTypeUnverified','Bytes','Modified'},fullfile(a,'CHINESE_SOURCE_CANDIDATES.csv'));
R06_note(fullfile(a,'RAW_AUDIT_STATUS.txt'),sprintf(['Found %d candidate .set files. Filenames are not proof of raw provenance.\n' ...
 'Raw reprocessing requires the reviewed RAW_MI_MANIFEST.csv; no automatic raw-to-clean equivalence claim.\n' ...
 'S207/S218 provider exclusions: Chang et al. 2025, Usage Notes, doi:10.1038/s41597-025-06147-6.\n' ...
 'S216/S229/S230 absent from submitted 25; reason unverified.\n' ...
 'If raw files are absent, obtain the original Figshare subject folders: doi:10.6084/m9.figshare.28831730.v2.'],size(rr,1)));
end

function R06_raw(root,out,cfg,rawRoot,release)
% Independent RAW sensitivity: only on explicitly verified MI source files.
% No arbitrary source matching, no overwrite of historical files.
manifest=fullfile(root,'RAW_MI_MANIFEST.csv');assert(isfile(manifest),'Reviewed RAW_MI_MANIFEST.csv not supplied; run inventory and review source first');
opts=detectImportOptions(manifest,'TextType','string');opts=setvartype(opts,{'Subject','SourceFile','VerifiedMI'},'string');D=readtable(manifest,opts);
assert(all(ismember({'Subject','Session','SourceFile','VerifiedMI'},D.Properties.VariableNames)),'Invalid raw manifest columns');
wanted=["S201","S202","S213"];assert(height(D)==12&&all(ismember(D.Subject,wanted))&&numel(unique(D.Subject+"_"+string(D.Session)))==12&&all(D.VerifiedMI=="YES"),'Require four reviewed MI sessions for each prespecified subject');
methods={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','Fixed18','PSD_K2','MEWT'};rd=fullfile(out,'R06A','RAW_SUBSET');if ~isfolder(rd),mkdir(rd);end
for si=1:numel(wanted)
 sid=char(wanted(si));target=fullfile(rd,sid);
 if R06_done(target,release,{'raw_trial_qc.csv','independent_folds.csv','independent_predictions.csv','signal_identity_candidates.csv','paired_status.txt'}),continue;end
 R06_prepare(target);Q=sortrows(D(D.Subject==sid,:),'Session');assert(isequal(Q.Session(:),(1:4)'),'Expected MI sessions 1-4');
 X=[];y=[];ids=[];qc=cell(0,10);sess=[];
 for j=1:4
  file=char(Q.SourceFile(j));if ~isfile(file)&&~isempty(rawRoot),file=fullfile(rawRoot,file);end;assert(isfile(file),'Raw source missing: %s',file);
  [xx,yy,id,r]=R06_loadRawSet(file,j,cfg);X=cat(1,X,xx);y=[y;yy];ids=[ids;id];sess=[sess;repmat(j,numel(yy),1)];qc=[qc;r]; %#ok<AGROW>
 end
 assert(numel(unique(ids))==numel(ids),'Duplicate raw trial keys');
 R06_table(qc,{'Session','EventIndex','Class','LatencySamples','RoundedCueSample','Status','PeakToPeak','RawFile','FsHz','RawTrialID'},fullfile(target,'raw_trial_qc.csv'));
 T=table(ids,sess,y);[X,~,~]=B_commonPreprocess(X,y,1000,T,cfg);fold=R06_folds(y,42);B_writeComplete(table(ids,sess,y,fold,'VariableNames',{'RawTrialID','Session','Label','Fold'}),fullfile(target,'raw_split_manifest.csv'));
 F=cell(0,15);P=cell(0,10);
 for k=1:5,[f,p]=R06_score(X,y,ids,find(fold~=k),find(fold==k),cfg,methods,sid,'RawDirect100Hz','IndependentRawCV',-1,-1,k);F=[F;f];P=[P;p];end %#ok<AGROW>
 R06_table(F,R06_foldNames(),fullfile(target,'independent_folds.csv'));R06_table(P,R06_predNames(),fullfile(target,'independent_predictions.csv'));
 % Exploratory conservative signal-identity audit against cleaned 7-channel EEG.
 % Correlation matching is NOT a source-event identity proof. No paired claim
 % unless unique mutual matches pass fixed thresholds and all folds remain usable.
 [xc,yc,fs,Tc,A]=R06_archived(root,cfg,'Chinese',sid);[xc,~,~]=B_commonPreprocess(xc,yc,fs,Tc,cfg);
 G=R06_normalizedRows(X);H=R06_normalizedRows(xc);R=G*H';[rv,ix]=max(R,[],2);[cv,jx]=max(R,[],1);r2=sort(R,2,'descend');c2=sort(R,1,'descend');matches=false(numel(y),1);I=cell(0,8);
 for j=1:numel(y)
  k=ix(j);rm=rv(j)-r2(j,2);cm=cv(k)-c2(2,k);matches(j)=rv(j)>=.95&&rm>=.05&&cm>=.05&&jx(k)==j&&y(j)==yc(k);
  I(end+1,:)={ids(j),k,y(j),yc(k),rv(j),rm,cm,matches(j)}; %#ok<AGROW>
 end
 R06_table(I,{'RawTrialID','ArchivedCleanTrialIndex','RawLabel','CleanLabel','Correlation','RawBestMargin','CleanBestMargin','MutualUniqueMatch'},fullfile(target,'signal_identity_candidates.csv'));
 rr=find(matches);ci=ix(rr);[ci,ord]=sort(ci);rr=rr(ord);ok=numel(unique(ci))==numel(ci)&&numel(ci)>=20;
 for k=1:5,ok=ok&&numel(unique(yc(ci(A.Fold(ci)==k))))==2&&numel(unique(yc(ci(A.Fold(ci)~=k))))==2;end
 if ok
  F=cell(0,15);P=cell(0,10);ff=A.Fold(ci);yy=yc(ci);
  for k=1:5
   tr=find(ff~=k);te=find(ff==k);
   [f,p]=R06_score(X(rr,:,:),yy,ci,tr,te,cfg,methods,sid,'RawDirect100Hz','ExploratorySignalMatchedCV',-1,-1,k);F=[F;f];P=[P;p];
   [f,p]=R06_score(xc(ci,:,:),yy,ci,tr,te,cfg,methods,sid,'ProviderClean100Hz','ExploratorySignalMatchedCV',-1,-1,k);F=[F;f];P=[P;p]; %#ok<AGROW>
  end
  R06_table(F,R06_foldNames(),fullfile(target,'matched_folds.csv'));R06_table(P,R06_predNames(),fullfile(target,'matched_predictions.csv'));
  R06_note(fullfile(target,'paired_status.txt'),sprintf('%d high-confidence signal-matched trials; exploratory only, not verified source event IDs. Matched analysis conditional on matching success.',numel(ci)));
 else
  R06_note(fullfile(target,'paired_status.txt'),sprintf('%d signal matches; insufficient coverage or class support for paired decoding. Independent raw CV retained; do not imply paired effect.',numel(ci)));
 end
 R06_note(fullfile(target,'DONE.txt'),release);fprintf('Completed independent raw analysis %s\n',sid);
end
R06_note(fullfile(out,'R06A','RAW_SUBSET_SUCCESS.txt'),'Independent raw subset sensitivity completed; verify provenance and eligibility before scientific claims. Not exact replication of provider manual cleaning.');
end
function A=R06_normalizedRows(X)
% Equal electrode contribution: correlation over time after per-channel normalization.
X=X-mean(X,3);X=X./max(sqrt(sum(X.^2,3)),eps);A=reshape(X,size(X,1),[]);A=A./max(sqrt(sum(A.^2,2)),eps);
end
function [X,y,ids,qc]=R06_loadRawSet(file,sess,cfg)
D=load(file,'-mat');if isfield(D,'EEG'),E=D.EEG;else,E=D;end
assert(isstruct(E)&&all(isfield(E,{'data','srate','nbchan','pnts','trials','chanlocs','event'})),'Unsupported EEGLAB .set structure');
assert(double(E.srate)==1000&&double(E.trials)==1,'Expected native continuous 1000-Hz raw recording, not preICA epochs');
labels=B_normalizeLabels({E.chanlocs.labels});ix=B_findCommon(labels,cfg.commonChannels,file);nch=double(E.nbchan);nt=double(E.pnts);
assert(numel(labels)==nch&&nch>=59,'Unexpected raw montage');
if isnumeric(E.data),x=double(E.data);assert(isequal(size(x),[nch nt]),'Raw EEG dimensions differ');x=x(ix,:);
elseif ischar(E.data)||isstring(E.data)
 f=fullfile(fileparts(file),char(E.data));assert(isfile(f),'Missing EEGLAB .fdt: %s',f);di=dir(f);assert(di.bytes==4*nch*nt,'Expected float32 EEGLAB binary size');fid=fopen(f,'rb','ieee-le');assert(fid>=0,'Cannot open raw binary');cl=onCleanup(@()fclose(fid));x=fread(fid,[nch nt],'single=>double');assert(isequal(size(x),[nch nt]),'Truncated raw binary');x=x(ix,:);clear cl;
else,error('Unsupported raw data pointer');end
assert(isstruct(E.event)&&all(isfield(E.event,{'type','latency'})),'Missing raw event fields');
code=nan(numel(E.event),1);lat=nan(size(code));boundary=false(size(code));
for j=1:numel(code)
 ty=E.event(j).type;if isnumeric(ty)&&isscalar(ty),code(j)=double(ty);elseif ischar(ty)||(isstring(ty)&&isscalar(ty)),v=strtrim(string(ty));code(j)=str2double(v);boundary(j)=strcmpi(v,'boundary');end
 q=E.event(j).latency;assert(isnumeric(q)&&isscalar(q)&&isfinite(q),'Invalid continuous event latency');lat(j)=double(q);
end
% Provider paradigm specifies 10 events for each of left/right/both per MI session.
assert(all([nnz(code==1),nnz(code==2),nnz(code==3)]==10),'Unexpected MI event counts: verify raw source and codes, do not guess');
cue=find(ismember(code,[1 2 3]));assert(all(diff(lat(cue))>0),'Cue events not in chronological order');
X=zeros(0,numel(ix),3000);y=zeros(0,1);ids=zeros(0,1);qc=cell(0,10);binary=find(ismember(code,[1 2]));
for j=1:numel(binary)
 e=binary(j);c=round(lat(e));ii=c+round(cfg.epochSec(1)*1000)+(0:2999);status='Keep';ptp=NaN;id=sess*1000+e;assert(e<1000,'Raw event key exceeds session capacity');
 if min(ii)<1||max(ii)>nt,status='OutOfRange';elseif any(lat(boundary)>=ii(1)&lat(boundary)<=ii(end)),status='BoundaryCrossing';else
  z=x(:,ii);if ~all(isfinite(z(:))),status='Nonfinite';elseif any(std(z,0,2)<=eps),status='FlatChannel';else
   ptp=max(max(z,[],2)-min(z,[],2));X(end+1,:,:)=reshape(z,[1 numel(ix) 3000]);y(end+1,1)=code(e);ids(end+1,1)=id; %#ok<AGROW>
  end
 end
 qc(end+1,:)={sess,e,code(e),lat(e),c,status,ptp,file,double(E.srate),id}; %#ok<AGROW>
end
assert(numel(unique(y))==2,'Raw MI session missing eligible class');
end
function names=R06_foldNames()
names={'Subject','Window','Protocol','TrainRun','TestRun','Fold','Method','NTrain','NTest','BalancedAccuracyPercent','AccuracyPercent','Ksignal','Fallback','BoundariesHz','NFeatures'};
end
function names=R06_predNames()
names={'Subject','Window','Protocol','TrainRun','TestRun','Fold','Method','TrialID','TrueLabel','PredictedLabel'};
end


function R06_selftest(cfg,out)
% Smoke test only, not manuscript evidence. Test both 3-s and short epochs.
rs=RandStream('mt19937ar','Seed',62026);methods={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','Fixed18','PSD_K2','MEWT'};yy=repmat([1;2],20,1);
for n=[300 120]
 tt=(0:n-1)/cfg.fs;X=randn(rs,40,7,n)*.35;
 for i=1:40
  z=sin(2*pi*10*tt+rand(rs)*2*pi);w=sin(2*pi*22*tt+rand(rs)*2*pi);
  if yy(i)==1,aa=[2;1;.5;1;1;1;.5];else,aa=[.5;1;2;1;1;.5;1];end
  X(i,:,:)=reshape(squeeze(X(i,:,:))+aa*z+flipud(aa)*w,[1 7 n]);
 end
 for j=1:numel(methods)
  [m,d]=R06_fit(X(1:30,:,:),yy(1:30),cfg,methods{j});[p,sc,t]=R06_predict(m,X(31:40,:,:),cfg);
  assert(numel(p)==10&&all(ismember(p,[1 2]))&&all(isfinite(sc))&&all(d>=0)&&all(t>=0),'R06 smoke test output invalid');
  for i=1:10,[q,~,~]=R06_predict(m,X(30+i,:,:),cfg);assert(q==p(i),'Smoke test single/batch prediction mismatch');end
 end
end
R06_note(fullfile(out,'SELFTEST_PASS.txt'),'Both 300- and 120-sample paths: 8 methods, batch/single inference consistency passed.');
fprintf('Synthetic software smoke tests passed (not scientific results).\n');
end

% Original R03 helper functions, unchanged.

function S=R03_readSubjects(file)
% Explicit text import: do not allow readtable to infer mixed IDs as numbers.
assert(isfile(file),'Missing archived subject manifest: %s',file);
fid=fopen(file,'rt');assert(fid>=0,'Cannot open subject manifest: %s',file);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fgetl(fid);assert(ischar(header)&&strcmp(strtrim(header),'Dataset,Subject'),'Unexpected subject manifest header');
v=textscan(fid,'%s%s','Delimiter',',','Whitespace','', 'ReturnOnError',false);
assert(numel(v)==2&&numel(v{1})==numel(v{2}),'Invalid subject manifest columns');
d=strtrim(string(v{1}));id=strtrim(string(v{2}));
assert(all(strlength(d)>0)&all(strlength(id)>0),'Empty dataset or subject identifier');
S=table(d,id,'VariableNames',{'Dataset','Subject'});
end

function [X,y,fs,trialinfo,labels]=R03_load(cfg,ds,sid)
switch ds
    case 'IVa'
        file=fullfile(cfg.paths.IVa,['data_set_IVa_' sid '.mat']);assert(isfile(file),'Missing %s',file);
        S=load(file);assert(isfield(S,'cnt')&&isfield(S,'mrk')&&isfield(S,'nfo'),'Invalid IVa format');
        fs=double(S.nfo.fs);Xall=double(S.cnt)*0.1;
        labels=B_normalizeLabels(S.nfo.clab); ix=B_findCommon(labels,cfg.commonChannels,['IVa ' sid]);
        pos=double(S.mrk.pos(:));yy=double(S.mrk.y(:));
        assert(numel(pos)==numel(yy),'IVa marker count mismatch');
        valid=isfinite(yy);classes=sort(unique(yy(valid)));assert(numel(classes)==2,'Expected two IVa classes');
        inds=find(valid); nT=round(diff(cfg.epochSec)*fs); X=zeros(numel(inds),numel(labels),nT);good=false(numel(inds),1);
        for j=1:numel(inds)
            t=inds(j); first=pos(t)+round(cfg.epochSec(1)*fs);
            ii=first+(0:nT-1);
            if min(ii)<1 || max(ii)>size(Xall,1),continue;end
            Xi=Xall(ii,:)';
            if all(isfinite(Xi(ix,:)),'all'),X(j,:,:)=Xi;good(j)=true;end
        end
        X=X(good,:,:);yy=yy(inds(good));y=ones(numel(yy),1);y(yy==classes(2))=2;
        trialinfo=table(repmat(string(sid),numel(y),1),inds(good),string(yy),...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'Chinese'
        f=fullfile(cfg.paths.Chinese,[sid '_MI_left_right_clean.mat']);assert(isfile(f),'Missing %s',f);
        S=load(f);assert(all(isfield(S,{'X','y','fs','chanlabels'})),'Chinese V3 format mismatch');
        fs=double(S.fs(1)); labels=B_normalizeLabels(S.chanlabels);ix=B_findCommon(labels,cfg.commonChannels,['Chinese ' sid]);
        yy=double(S.y(:));xx=double(S.X); sz=size(xx);
        if sz(1)==numel(yy)&&sz(3)==numel(labels), xx=permute(xx,[1 3 2]);
        elseif sz(1)==numel(yy)&&sz(2)==numel(labels),xx=xx;
        elseif sz(3)==numel(yy)&&sz(1)==numel(labels),xx=permute(xx,[3 1 2]);
        elseif sz(2)==numel(yy)&&sz(1)==numel(labels),xx=permute(xx,[2 1 3]);
        else,error('Chinese X dimension labels/trials mismatch');end
        assert(isfield(S,'times_sec'),['Missing times_sec: cue-aligned time axis ' ...
            'must be verified rather than silently inferred']);
        t=double(S.times_sec(:));assert(numel(t)==size(xx,3),'Time axis mismatch');
        goodT=find(t>=cfg.epochSec(1)-1e-8 & t<cfg.epochSec(2)-1e-8);
        assert(numel(goodT)==round(diff(cfg.epochSec)*fs),'Chinese window duration mismatch');
        mask=ismember(yy,[1 2]);orig=find(mask);X=xx(mask,:,goodT);y=yy(mask);
        assert(all(isfinite(X(:,ix,:)),'all'),'Nonfinite common Chinese epochs');
        trialinfo=table(repmat(string(sid),numel(y),1),orig,y,...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'IV2a'
        lc=cfg;lc.dataDir=cfg.paths.IV2a;lc.labelDir=cfg.paths.IV2aLabels;lc.nEEG=22;lc.fsExpected=250;
        [Xt,yt,Xe,ye,testIDs,record,fs]=loadIV2aBinary(sid,lc);
        X=cat(1,Xt,Xe);labels=B_normalizeLabels(cfg.iv2aChannels);
        y=[yt;ye];
        trialinfo=table(repmat(string(sid),numel(y),1),...
            [repmat("T",numel(yt),1);repmat("E",numel(ye),1)],...
            [record.TrainOriginalIDs(:);testIDs(:)],y,...
            'VariableNames',{'Subject','Session','TrialID','OriginalLabel'});
    case 'Netherlands'
        lc=cfg;lc.dataDir=cfg.paths.Netherlands;lc.fsExpected=250;lc.nEEG=16;
        [runs,~]=loadNetherlandsSubject(str2double(sid),lc);
        [X,y,idx]=combineSelectedRuns(runs,0:3);
        labels=B_normalizeLabels(cfg.netherlandsChannels);fs=250;
        trialinfo=table(repmat(string(sid),numel(y),1),idx.Run,idx.OriginalTrial,idx.GlobalTrial,y,...
            'VariableNames',{'Subject','Run','OriginalTrial','GlobalTrial','OriginalLabel'});
    otherwise,error('Unsupported dataset');
end
assert(size(X,1)==numel(y),'EEG label count mismatch');
assert(size(X,2)==numel(labels),'Full channel-label mismatch');
assert(numel(unique(y))==2 && all(ismember(y,[1 2])),'Binary labels must be 1,2');
end

function [X,y,T]=B_commonPreprocess(X,y,fs,T,cfg)
% Fixed resampling of EACH EPOCH (not the continuous EEG); anti-alias FIR in resample.
assert(fs>=cfg.fs,'No upsampling required/expected.');
[p,q]=rat(cfg.fs/fs,1e-10);
n=size(X,1);ch=size(X,2);tgt=round(diff(cfg.epochSec)*cfg.fs);
Xnew=zeros(n,ch,tgt);
for i=1:n
    Xi=squeeze(X(i,:,:))';
    if p~=q,Yi=resample(Xi,p,q);else,Yi=Xi;end
    assert(size(Yi,1)==tgt,'Resample length mismatch: expected %d got %d',tgt,size(Yi,1));
    assert(all(isfinite(Yi(:))),'Nonfinite EEG after resampling');
    Xnew(i,:,:)=Yi';
end
X=bandpassEpochs(Xnew,cfg.fs,cfg.bandHz);
X=X-mean(X,3);
assert(all(isfinite(X(:))),'Bad preprocessing data');
y=double(y(:));assert(height(T)==numel(y),'Trial metadata mismatch');
end

function B_writeComplete(T,file)
% Write to a temporary file then move to avoid misidentifying partial results.
tmp=[file '.partial'];writetable(T,tmp,'FileType','text','Delimiter',',');movefile(tmp,file,'f');
end

function labels=B_normalizeLabels(raw)
if iscell(raw),labels=string(raw(:));
elseif isstring(raw),labels=raw(:);
elseif ischar(raw),labels=string(cellstr(raw));
else,error('Unrecognised channel labels');end
labels=upper(strtrim(labels));
end

function idx=B_findCommon(raw,wanted,where)
idx=zeros(1,numel(wanted));
for i=1:numel(wanted)
    h=find(strcmpi(raw,wanted{i}));assert(numel(h)==1,'Expected unique electrode %s in %s',wanted{i},where);idx(i)=h;
end
fprintf('%s verified common EEG montage: %s\n',where,strjoin(wanted,', '));
end

% BEGIN provenance-preserved source loaders with explicit harmonised QC edits

function [Xtrain,yTrain,Xtest,yTest,keptTestIDs,info,fs] = loadIV2aBinary(subject,cfg)
    % Load BioSig GDFs and align official labels in original trial order.
    % Deterministic unsupervised QC: exclude any artifact-clean binary trial
    % whose required 22-channel EEG epoch contains even one NaN/Inf.
    % Never interpolate/zero-fill missing measurements. Preserve trial IDs.
    trainFile=fullfile(cfg.dataDir,[subject 'T.gdf']);
    testFile=fullfile(cfg.dataDir,[subject 'E.gdf']);
    labFile=fullfile(cfg.labelDir,[subject 'E.mat']);
    assert(isfile(trainFile) && isfile(testFile) && isfile(labFile), ...
        'Missing GDF recording or official evaluation label MAT for %s',subject);
    [rawTrain,Htrain]=sload(trainFile);
    [rawTest,Htest]=sload(testFile);
    if isfield(Htrain,'Label')
        names=B_normalizeLabels(Htrain.Label);
        names=regexprep(names,'^EEG[-_ ]*','');
        if numel(names)>=cfg.nEEG
            if all(ismember(upper(string(cfg.iv2aChannels)),names(1:cfg.nEEG)))
                assert(isequal(names(1:cfg.nEEG),upper(string(cfg.iv2aChannels(:)))),'IV2a unexpected physical electrode order');
            else
                warning('IV2a GDF channel names are not standard anatomical labels; confirm official 22-electrode indexing independently.');
            end
        end
    end
    fs=double(Htrain.SampleRate);
    assert(fs==cfg.fsExpected && double(Htest.SampleRate)==fs, ...
        'Unexpected sampling frequency for %s',subject);
    assert(size(rawTrain,2)>=cfg.nEEG && size(rawTest,2)>=cfg.nEEG, ...
        'Unexpected EEG channel count in %s',subject);

    trainType=double(Htrain.EVENT.TYP(:));
    trainPos=double(Htrain.EVENT.POS(:));
    testType=double(Htest.EVENT.TYP(:));
    testPos=double(Htest.EVENT.POS(:));
    idxTrain=ismember(trainType,[769 770 771 772]);
    idxTest=testType==783;
    posTrain=trainPos(idxTrain);
    posTest=testPos(idxTest);
    yTrainAll=trainType(idxTrain)-768;
    Lab=load(labFile);
    assert(isfield(Lab,'classlabel'),'Evaluation classlabel not found.');
    yTestAll=double(Lab.classlabel(:));
    duplicateLabelFile=fullfile(cfg.dataDir,[subject 'E.mat']);
    if isfile(duplicateLabelFile)
        alternate=load(duplicateLabelFile);
        if isfield(alternate,'classlabel')
            assert(isequaln(double(alternate.classlabel(:)),yTestAll), ...
                ['Conflicting AxxE.mat label copies for %s. ' ...
                 'Review official label provenance before processing.'],subject);
        end
    end
    assert(numel(posTrain)==288 && numel(posTest)==288 && numel(yTestAll)==288, ...
        'Incorrect cue-to-label count in %s',subject);
    assert(all(diff(posTrain)>0)&&all(diff(posTest)>0), ...
        'Events not in chronological order in %s',subject);
    assert(all(ismember(yTrainAll,1:4))&&all(ismember(yTestAll,1:4)), ...
        'Unexpected MI labels in %s',subject);
    assert(isfield(Htrain,'ArtifactSelection') && isfield(Htest,'ArtifactSelection'), ...
        'Missing artifact flags for %s. Do not silently ignore.',subject);
    artTrain=double(Htrain.ArtifactSelection(:));
    artTest=double(Htest.ArtifactSelection(:));
    assert(numel(artTrain)==288 && numel(artTest)==288, ...
        'Artifact flag length mismatch in %s',subject);
    assert(all(ismember(artTrain,[0 1]))&&all(ismember(artTest,[0 1])), ...
        'Unexpected artifact flag values in %s',subject);

    nTime=round((cfg.epochEndSec-cfg.epochStartSec)*fs);
    startOffset=round(cfg.epochStartSec*fs);

    % Every original trial appears once in EpochQC (even other classes).
    Q=cell(576,8);
    for j=1:288
        Q(j,:)={subject,'T',j,yTrainAll(j),artTrain(j),'OtherClass',NaN,NaN};
        Q(j+288,:)={subject,'E',j,yTestAll(j),artTest(j),'OtherClass',NaN,NaN};
        if ismember(yTrainAll(j),[1 2]) && artTrain(j)~=0
            Q(j,6)={'ArtifactFlagged'};
        end
        if ismember(yTestAll(j),[1 2]) && artTest(j)~=0
            Q(j+288,6)={'ArtifactFlagged'};
        end
    end

    chosenTrain=find(ismember(yTrainAll,[1 2]) & artTrain==0);
    chosenTest=find(ismember(yTestAll,[1 2]) & artTest==0);
    Xtrain=zeros(numel(chosenTrain),cfg.nEEG,nTime);
    Xtest=zeros(numel(chosenTest),cfg.nEEG,nTime);
    trainGood=false(numel(chosenTrain),1);
    testGood=false(numel(chosenTest),1);

    for ii=1:numel(chosenTrain)
        trialID=chosenTrain(ii);
        idx=posTrain(trialID)+startOffset+(0:nTime-1);
        assert(idx(1)>=1 && idx(end)<=size(rawTrain,1), ...
            '%s T trial %d epoch out of range.',subject,trialID);
        Xi=double(rawTrain(idx,1:cfg.nEEG))';
        bad=~isfinite(Xi(cfg.commonIndexIV2a,:)); % harmonised common-montage QC ONLY
        if any(bad(:))
            Q(trialID,6:8)={'DroppedNonfinite',nnz(bad),nnz(any(bad,2))};
            continue;
        end
        trainGood(ii)=true;
        Q(trialID,6:8)={'Kept',0,0};
        Xtrain(ii,:,:)=Xi-mean(Xi,2);
    end
    for ii=1:numel(chosenTest)
        trialID=chosenTest(ii);
        idx=posTest(trialID)+startOffset+(0:nTime-1);
        assert(idx(1)>=1 && idx(end)<=size(rawTest,1), ...
            '%s E trial %d epoch out of range.',subject,trialID);
        Xi=double(rawTest(idx,1:cfg.nEEG))';
        bad=~isfinite(Xi(cfg.commonIndexIV2a,:)); % harmonised common-montage QC ONLY
        if any(bad(:))
            Q(trialID+288,6:8)={'DroppedNonfinite',nnz(bad),nnz(any(bad,2))};
            continue;
        end
        testGood(ii)=true;
        Q(trialID+288,6:8)={'Kept',0,0};
        Xtest(ii,:,:)=Xi-mean(Xi,2);
    end
    clear rawTrain rawTest

    Xtrain=Xtrain(trainGood,:,:);
    Xtest=Xtest(testGood,:,:);
    chosenTrain=chosenTrain(trainGood);
    chosenTest=chosenTest(testGood);
    yTrain=yTrainAll(chosenTrain);
    yTest=yTestAll(chosenTest);
    keptTestIDs=chosenTest(:);

    assert(numel(unique(yTrain))==2 && numel(unique(yTest))==2, ...
        'Binary classes missing after quality control in %s',subject);
    assert(numel(yTrain)==size(Xtrain,1) && numel(yTest)==size(Xtest,1), ...
        'Label-epoch alignment failure in %s',subject);
    assert(all(isfinite(Xtrain(:,cfg.commonIndexIV2a,:)),'all') && ...
           all(isfinite(Xtest(:,cfg.commonIndexIV2a,:)),'all'), ...
        'Nonfinite data remained after QC in %s',subject);

    trainDropped=sum(~trainGood);
    testDropped=sum(~testGood);
    trainFrac=trainDropped/max(1,numel(trainGood));
    testFrac=testDropped/max(1,numel(testGood));
    if trainFrac>cfg.warnIfNonfiniteDropFractionExceeds || ...
            testFrac>cfg.warnIfNonfiniteDropFractionExceeds
        warning(['%s nonfinite drop fraction T=%.1f%% E=%.1f%% exceeds ' ...
            'QC threshold; review EpochQC.csv BEFORE interpreting results.'], ...
            subject,100*trainFrac,100*testFrac);
    end
    info=struct('TrainAll',288,'TestAll',288, ...
        'TrainCleanBinary',numel(yTrain), ...
        'TestCleanBinary',numel(yTest), ...
        'TrainArtifactCount',sum(artTrain), ...
        'TestArtifactCount',sum(artTest), ...
        'TrainBinaryArtifactCleanBeforeFinite',numel(trainGood), ...
        'TestBinaryArtifactCleanBeforeFinite',numel(testGood), ...
        'TrainNonfiniteDropped',trainDropped, ...
        'TestNonfiniteDropped',testDropped, ...
        'TrainOriginalIDs',chosenTrain(:),'TestOriginalIDs',chosenTest(:), ...
        'QCRows',{Q});
end

function [runs,qcRows]=loadNetherlandsSubject(sid,cfg)
    % One EEG file and events file per run; BIDS sample columns are
    % zero-based. Records in MATLAB EDF timetables must be concatenated
    % IN CHRONOLOGICAL RECORD ORDER, never column-major.
    subject=sprintf('sub-%d',sid);
    eegDir=fullfile(cfg.dataDir,subject,'ses-0','eeg');
    assert(isfolder(eegDir),'No EEG folder: %s',eegDir);
    fs=cfg.fsExpected;
    offset=round(cfg.epochStartSec*fs);
    nT=round((cfg.epochEndSec-cfg.epochStartSec)*fs);
    expectedLabels=["F3","Fz","F4","FC5","FC1","FC2","FC6",...
        "T7","C3","C4","Cz","T8","CP5","CP1","CP2","CP6"];
    runs=repmat(struct('X',[],'y',[],'Run',[],'OriginalTrial',[],...
        'GlobalTrial',[]),1,4);
    qcRows={};
    for ri=1:4
        runID=ri-1;
        match=dir(fullfile(eegDir,sprintf('*_run-%d_eeg.edf',runID)));
        assert(numel(match)==1,...
            'Expected precisely one run-%d EDF in %s, found %d.',...
            runID,eegDir,numel(match));
        edfFile=fullfile(match(1).folder,match(1).name);
        eventsFile=strrep(edfFile,'_eeg.edf','_events.tsv');
        assert(isfile(eventsFile),'Events file missing: %s',eventsFile);

        info=edfinfo(edfFile);
        lbls=strtrim(string(info.SignalLabels(:))');
        assert(numel(lbls)==cfg.nEEG,'Expected %d EEG channels.',cfg.nEEG);
        assert(isequal(upper(lbls),upper(expectedLabels)),...
            'Unexpected montage or channel order in %s.',edfFile);
        fsPerChannel=double(info.NumSamples(:))./seconds(info.DataRecordDuration);
        assert(all(abs(fsPerChannel-fs)<1e-5),'EDF sampling-rate mismatch.');

        TT=edfread(edfFile);
        nColumns=numel(TT.Properties.VariableNames);
        assert(nColumns==cfg.nEEG,'EDF data: expected %d channels, got %d.',...
            cfg.nEEG,nColumns);

        % Critical: enforce sample order across EDF data records.
        X=[];
        for c=1:cfg.nEEG
            seg=TT{:,c};
            if iscell(seg)
                chunk=cellfun(@(q)double(q(:)),seg,'UniformOutput',false);
                sig=vertcat(chunk{:});
            elseif isnumeric(seg)
                if size(seg,1)==height(TT) && size(seg,2)>1
                    sig=reshape(double(seg.'),[],1);
                else
                    sig=double(seg(:));
                end
            else
                error('Unsupported EDF timetable channel representation.');
            end
            if c==1, X=zeros(numel(sig),cfg.nEEG); end
            assert(numel(sig)==size(X,1),'EDF channel lengths differ.');
            X(:,c)=sig;
        end
        clear TT;

        E=readtable(eventsFile,'FileType','text','Delimiter','\t');
        assert(all(ismember({'onset','trial_type','sample'},E.Properties.VariableNames)),...
            'Missing required event columns.');
        types=string(E.trial_type);
        mask=(types=="left_hand") | (types=="right_hand");
        typeTrial=types(mask);
        sample0=double(E.sample(mask));
        onset=double(E.onset(mask));
        edge0=double(E.sample(types=="EDGE boundary"));
        nCand=numel(sample0);

        if cfg.requireEachRun40Trials
            assert(nCand==40 && sum(typeTrial=="left_hand")==20 && ...
                sum(typeTrial=="right_hand")==20,...
                'Run %d of %s has unexpected cues or class counts.',runID,subject);
        end
        assert(all(isfinite(sample0)) && all(diff(sample0)>0),...
            'Invalid cue-sample order.');
        assert(all(abs(onset*fs-sample0)<=1.1),...
            'BIDS event onset/sample alignment mismatch.');
        yCand=ones(nCand,1);
        yCand(typeTrial=="right_hand")=2;

        Xi=zeros(0,cfg.nEEG,nT);
        labels=zeros(0,1);
        origIDs=zeros(0,1);
        globIDs=zeros(0,1);
        nDropped=0;
        for ti=1:nCand
            id0=sample0(ti);
            first0=id0+offset;
            last0=first0+nT-1;
            first=first0+1; last=last0+1;  % convert to MATLAB indexing
            if cfg.epochEndSec <= 0
                % NO samples at/after the target imagery cue in the control.
                assert(last0<id0, ...
                    'Pre-cue negative-control epoch reaches target cue.');
            end
            crossedEdge=any(edge0>=first0 & edge0<=last0);
            validBounds=first>=1 && last<=size(X,1);
            nBad=NaN;
            status='keep';
            if ~validBounds
                status='out_of_range';
                nDropped=nDropped+1;
            elseif crossedEdge
                status='boundary_crossing';
                nDropped=nDropped+1;
            else
                epoch=double(X(first:last,:))';  % channel x time
                nBad=nnz(~isfinite(epoch(cfg.commonIndexNL,:))); % harmonised common-montage QC
                if nBad>0
                    status='nonfinite';
                    nDropped=nDropped+1;
                else
                    if cfg.removeEpochMean
                        epoch=epoch-mean(epoch,2);
                    end
                    Ni=size(Xi,1)+1;
                    Xi(Ni,:,:)=reshape(epoch,[1 cfg.nEEG nT]); %#ok<AGROW>
                    labels(Ni,1)=yCand(ti); %#ok<AGROW>
                    origIDs(Ni,1)=ti; %#ok<AGROW>
                    globIDs(Ni,1)=runID*40+ti; %#ok<AGROW>
                end
            end
            qcRows(end+1,:)={subject,runID,ti,runID*40+ti,...
                yCand(ti),sample0(ti),status,nBad,double(crossedEdge)}; %#ok<AGROW>
        end
        if nCand>0 && nDropped/nCand>cfg.warnIfQCdropFractionExceeds
            warning('%s Run %d: %.1f%% of candidate trials discarded.',...
                subject,runID,100*nDropped/nCand);
        end
        assert(numel(labels)>=4 && numel(unique(labels))==2,...
            'Run %d contains too few clean trials or an empty class.',runID);
        runs(ri)=struct('X',Xi,'y',labels,'Run',runID,...
            'OriginalTrial',origIDs,'GlobalTrial',globIDs);
    end
end

function [X,y,trialInfo]=combineSelectedRuns(runs,runIDs)
    assert(~isempty(runIDs),'Empty run-ID list.');
    assert(all(ismember(runIDs,0:3)),'Invalid run-ID.');
    X=[]; y=[]; run=[]; originalTrial=[]; globalTrial=[];
    for k=runIDs
        rr=runs(k+1);
        assert(rr.Run==k,'Run structure mismatch.');
        X=cat(1,X,rr.X);
        y=[y;rr.y]; %#ok<AGROW>
        n=numel(rr.y);
        run=[run;repmat(k,n,1)]; %#ok<AGROW>
        originalTrial=[originalTrial;rr.OriginalTrial]; %#ok<AGROW>
        globalTrial=[globalTrial;rr.GlobalTrial]; %#ok<AGROW>
    end
    assert(numel(y)==size(X,1),'Trial label alignment failure.');
    trialInfo=struct('Run',run,'OriginalTrial',originalTrial,...
        'GlobalTrial',globalTrial);
end


% BEGIN shared corrected V3 engine from original executed IV2a pipeline

function Xout = bandpassEpochs(X, fs, bandHz)
    % X: trials x channels x time. Filtering uses fixed, pre-specified bands;
    % no label/test information is learned here.
    Xout = zeros(size(X));
    Wn = bandHz ./ (fs/2);
    Wn(1) = max(Wn(1), 0.001);
    Wn(2) = min(Wn(2), 0.999);
    if Wn(2) <= Wn(1)
        error('Invalid bandpass band: %.2f-%.2f Hz', bandHz(1), bandHz(2));
    end
    [b,a] = butter(4, Wn, 'bandpass');
    for i = 1:size(X,1)
        Xi = squeeze(X(i,:,:))';      % time x channels
        Yi = filtfilt(b,a,double(Xi));
        Xout(i,:,:) = Yi';
    end
end

function model = learnTSGCEWDModel(X, fs, cfg)
    % X: trials x channels x time
    % This function uses the corrected synthetic-stage CS-PMD automatic-K logic.
    % It does not use labels, validation trials, true K, or true boundaries.
    [nTrial, nChan, nT] = size(X);
    nfft = max(512, 2^nextpow2(nT));
    fFull = (0:(nfft/2)) * fs / nfft;
    bandMask = fFull >= cfg.evidenceBandHz(1) & fFull <= cfg.evidenceBandHz(2);
    f = fFull(bandMask);
    nF = numel(f);

    Psum = zeros(1, nF);
    trialMeanP = zeros(nTrial, nF);
    Fcoef = complex(zeros(nTrial, nChan, nF));

    for r = 1:nTrial
        Xi = squeeze(X(r,:,:));              % channels x time
        Fi = fft(Xi, nfft, 2);
        Fi = Fi(:, 1:(nfft/2+1));
        FiBand = Fi(:, bandMask);
        Pi = abs(FiBand).^2;
        PiNorm = Pi ./ (sum(Pi, 2) + eps);
        Psum = Psum + sum(PiNorm, 1);
        trialMeanP(r,:) = mean(PiNorm, 1);
        Fcoef(r,:,:) = FiBand;
    end

    Pbar = Psum ./ (nTrial * nChan + eps);

    kappa = zeros(1, nF);
    for fi = 1:nF
        A = squeeze(Fcoef(:,:,fi));           % trials x channels
        S = (A' * A) ./ max(nTrial, 1);       % Hermitian cross-spectral matrix
        trS = real(trace(S));
        if trS <= eps
            kappa(fi) = 0;
        else
            ev = eig((S + S')/2);
            kappa(fi) = max(real(ev)) / (trS + eps);
        end
    end

    stab = zeros(1, nF);
    for fi = 1:nF
        mu = mean(trialMeanP(:,fi));
        sd = std(trialMeanP(:,fi));
        stab(fi) = 1 / (1 + sd/(mu + eps));
    end

    Pn = normalize01(smoothVector(Pbar, cfg.consensusSmoothBins));
    Kn = normalize01(smoothVector(kappa, cfg.consensusSmoothBins));
    Sn = normalize01(smoothVector(stab, cfg.consensusSmoothBins));

    % R02 optional ablation: remove a curve at every subsequent stage.
    % This branch is absent in the frozen baseline configuration.
    if isfield(cfg,'R02_omit')
        omit=logical(cfg.R02_omit);
        assert(numel(omit)==3 && ~all(omit),'Invalid ablation flags');
        if omit(1), Pn(:)=0;cfg.alphaPower=0;end
        if omit(2), Kn(:)=0;cfg.betaCoherence=0;end
        if omit(3), Sn(:)=0;cfg.gammaStability=0;end
    end

    Q = (Pn .^ cfg.alphaPower) .* ((cfg.consensusFloor + Kn) .^ cfg.betaCoherence) .* ...
        ((cfg.consensusFloor + Sn) .^ cfg.gammaStability);
    Q = normalize01(smoothVector(Q, cfg.consensusSmoothBins));

    [peakAnchors, Ksignal, sel] = estimateKandPeaks_CSPMD(f, Q, Pn, Kn, Sn, cfg);
    peakAnchors = sort(peakAnchors(:)');

    internalBoundaries = zeros(1, max(Ksignal-1,0));
    for i = 1:(Ksignal-1)
        internalBoundaries(i) = svmbBoundary(f, Q, Pn, Kn, Sn, peakAnchors(i), peakAnchors(i+1), cfg);
    end

    boundariesHz = [0, internalBoundaries, cfg.residualCutoffHz, fs/2];
    boundariesHz = enforceIncreasingBoundaries(boundariesHz, fs);

    model = struct();
    model.fEvidence = f;
    model.Pn = Pn;
    model.Kn = Kn;
    model.Sn = Sn;
    model.Q = Q;
    model.peakAnchorsHz = peakAnchors;
    model.peakScores = sel.peakQuality;
    model.boundariesHz = boundariesHz;
    model.Ksignal = Ksignal;                  % signal K from CS-PMD peak anchors
    model.Ktotal = numel(boundariesHz) - 1;    % includes residual filter
    model.residualModes = model.Ktotal - model.Ksignal;
    model.modeDiscovery = sel.modeDiscovery;
    model.boundarySource = "SVMB-" + sel.boundarySource;
    model.fallbackUsed = sel.fallbackUsed;
    model.KSelectionScore = sel.KSelectionScore;
    % Diagnostics only: no modification to spectral learning.
    model.numDetectedPeaks=sel.numDetectedPeaks;
    model.numAfterQuality=sel.numAfterQuality;
    model.numAfterSeparation=sel.numAfterSeparation;
    model.rawKappa=kappa;
    model.rawStability=stab;

end

function [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(f,q,p,c,s,cfg)
    % Coherence-Stability Persistent Mode Discovery (CS-PMD), adapted from
    % the corrected synthetic validation code. No true K or true boundary is used.
    q = normalize01(q(:).');
    p = normalize01(p(:).');
    c = normalize01(c(:).');
    s = normalize01(s(:).');
    f = f(:).';

    minK = min(cfg.K_signal_range);
    maxK = max(cfg.K_signal_range);
    df = mean(diff(f));

    support = normalize01(0.50*q + 0.18*p + 0.18*c + 0.14*s);
    csGate = 0.35 + 0.35*c + 0.30*s;
    robustSupport = normalize01(support .* csGate);

    scaleWins = unique(max(3, round(cfg.consensusSmoothBins .* cfg.persistenceScales)));
    for ii = 1:numel(scaleWins)
        if mod(scaleWins(ii),2)==0, scaleWins(ii)=scaleWins(ii)+1; end
    end
    scaleCurves = zeros(numel(scaleWins),numel(f));
    for ii = 1:numel(scaleWins)
        scaleCurves(ii,:) = normalize01(smoothVector(robustSupport,scaleWins(ii)));
    end

    fine = scaleCurves(1,:);
    ispk = false(size(fine));
    ispk(2:end-1) = fine(2:end-1)>fine(1:end-2) & fine(2:end-1)>=fine(3:end);
    loc = find(ispk);

    if ~isempty(loc)
        localProm = zeros(size(loc));
        for ii = 1:numel(loc)
            j = loc(ii);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            localProm(ii) = fine(j) - min(fine(L:R));
        end
        minAbs = max(cfg.peakAbsThreshold, cfg.peakRelativeThreshold*max(fine));
        keep = fine(loc)>=minAbs & localProm>=cfg.peakLocalPromFrac;
        loc = loc(keep);
    end

    numDetected = numel(loc);
    numAfterQuality=NaN;numAfterSeparation=NaN;
    fallbackUsed = false;
    source = "CS-PMD-persistent";

    if isempty(loc)
        fallbackUsed = true;
        source = "CS-PMD-weighted-cluster-fallback";
        Ksig = minK;
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    else
        candF = f(loc);
        candFine = fine(loc);
        candP = interp1(f,p,candF,'linear','extrap');
        candC = interp1(f,c,candF,'linear','extrap');
        candS = interp1(f,s,candF,'linear','extrap');

        candPersistence = zeros(size(candF));
        for jj = 1:numel(candF)
            hits = 0;
            vals = zeros(1,numel(scaleWins));
            for sc = 1:numel(scaleWins)
                yc = scaleCurves(sc,:);
                pk = false(size(yc));
                pk(2:end-1) = yc(2:end-1)>yc(1:end-2) & yc(2:end-1)>=yc(3:end);
                near = find(pk & abs(f-candF(jj))<=cfg.persistenceMatchHz);
                if ~isempty(near)
                    hits = hits + 1;
                    vals(sc) = max(yc(near));
                else
                    [~,nearest] = min(abs(f-candF(jj)));
                    vals(sc) = yc(nearest);
                end
            end
            candPersistence(jj) = 0.60*(hits/numel(scaleWins)) + 0.40*mean(vals);
        end

        candProm = zeros(size(candF));
        for jj = 1:numel(candF)
            j = loc(jj);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            candProm(jj) = fine(j) - min(fine(L:R));
        end
        candProm = normalize01(candProm);

        peakQuality = candFine .* ...
            (0.35 + 0.25*candC + 0.25*candS + 0.15*candP) .* ...
            (0.50 + 0.50*candPersistence) .* ...
            (0.50 + 0.50*candProm);
        peakQuality = normalize01(peakQuality);

        qualityFloor = max(cfg.peakQualityMinFrac, 0.20*max(peakQuality));
        keep = candPersistence >= cfg.persistenceMin & peakQuality >= qualityFloor;
        if sum(keep) < minK
            keep = peakQuality >= qualityFloor;
        end

        numAfterQuality=sum(keep);
        candF = candF(keep);
        peakQuality = peakQuality(keep);

        if numel(candF) < minK
            fallbackUsed = true;
            source = "CS-PMD-coverage-repair";
            Ksig = minK;
            peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
            peakQuality = ones(size(peaks));
        else
            [~,ord] = sort(peakQuality,'descend');
            candF = candF(ord); peakQuality = peakQuality(ord);
            selected = [];
            selectedQ = [];
            for jj = 1:numel(candF)
                if isempty(selected) || all(abs(candF(jj)-selected)>=cfg.peakMinDistanceHz)
                    selected(end+1) = candF(jj); %#ok<AGROW>
                    selectedQ(end+1) = peakQuality(jj); %#ok<AGROW>
                end
                if numel(selected) >= maxK, break; end
            end
            selected = selected(:).'; selectedQ = selectedQ(:).';
            numAfterSeparation=numel(selected);

            if numel(selected) < minK
                fallbackUsed = true;
                source = "CS-PMD-cluster-repair";
                Ksig = minK;
                peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
                peakQuality = ones(size(peaks));
            else
                maxCandK = min(numel(selected),maxK);
                totalQ = sum(selectedQ(1:maxCandK)) + eps;
                cumQ = cumsum(selectedQ(1:maxCandK)) / totalQ;
                Kcoverage = find(cumQ >= cfg.peakEnergyCoverage, 1, 'first');
                if isempty(Kcoverage), Kcoverage = maxCandK; end
                Kcoverage = max(minK,min(Kcoverage,maxCandK));

                bestScore = -inf;
                bestK = Kcoverage;
                for K = minK:maxCandK
                    pk = sort(selected(1:K));
                    qk = selectedQ(1:K);
                    sepPenalty = 0;
                    if K>1
                        sepPenalty = sum(max(0,cfg.mergeMinModeWidthHz-diff(pk))) / cfg.mergeMinModeWidthHz;
                    end
                    coverageGain = sum(qk)/totalQ;
                    score = coverageGain - cfg.modelPenalty*K - 0.08*sepPenalty;
                    if K == Kcoverage
                        score = score + 0.04;
                    end
                    if score > bestScore
                        bestScore = score;
                        bestK = K;
                    end
                end

                Ksig = bestK;
                % CRITICAL: quality and anchor must retain their pairing after sort.
                [peaks, peakSortOrder] = sort(selected(1:Ksig));
                peakQuality = selectedQ(peakSortOrder);
            end
        end
    end

    if numel(peaks) > minK
        [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,robustSupport,peaks,peakQuality,cfg,minK);
    end

    Ksig = numel(peaks);
    if numel(unique(round(peaks,3))) < Ksig
        fallbackUsed = true;
        source = "CS-PMD-quantile-repair";
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    end

    sel = struct();
    sel.K_signal = Ksig;
    sel.fallbackUsed = fallbackUsed;
    sel.numDetectedPeaks = numDetected;
    sel.numAfterQuality=numAfterQuality;
    sel.numAfterSeparation=numAfterSeparation;
    sel.peaksHz = peaks;
    sel.peakQuality = peakQuality;
    sel.boundarySource = source;
    sel.modeDiscovery = "CS-PMD-autoK-synthetic-matched";
    sel.KSelectionScore = sum(interp1(f,robustSupport,peaks,'linear','extrap')) - cfg.modelPenalty*Ksig;
end

function [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,support,peaks,peakQuality,cfg,minK)
    [peaks, peakSortOrder] = sort(peaks(:).');
    peakQuality = peakQuality(:).';
    if numel(peakQuality) ~= numel(peaks)
        peakQuality = interp1(f,support,peaks,'linear','extrap');
    else
        peakQuality = peakQuality(peakSortOrder);
    end

    changed = true;
    while changed && numel(peaks) > minK
        changed = false;
        K = numel(peaks);
        removeIdx = [];

        for i = 2:K-1
            neigh = max(peakQuality([i-1 i+1]));
            if peakQuality(i) < cfg.mergeWeakPeakRatio * neigh
                removeIdx = i;
                break;
            end
        end

        if isempty(removeIdx)
            d = diff(peaks);
            [minD,di] = min(d);
            if minD < cfg.mergeMinModeWidthHz
                if peakQuality(di) <= peakQuality(di+1)
                    removeIdx = di;
                else
                    removeIdx = di+1;
                end
            end
        end

        if isempty(removeIdx)
            for i = 1:K-1
                idx = f>=peaks(i) & f<=peaks(i+1);
                if any(idx)
                    valley = min(support(idx));
                    pkMin = min(peakQuality(i),peakQuality(i+1));
                    depth = pkMin - valley;
                    if depth < cfg.mergeShallowValleyFrac * max(peakQuality)
                        if peakQuality(i) <= peakQuality(i+1)
                            removeIdx = i;
                        else
                            removeIdx = i+1;
                        end
                        break;
                    end
                end
            end
        end

        if ~isempty(removeIdx) && numel(peaks)-1 >= minK
            peaks(removeIdx) = [];
            peakQuality(removeIdx) = [];
            changed = true;
        end
    end
end

function peaks = evidenceClusterPeaks(f,score,K)
    f = f(:); score = normalize01(score(:));
    w = score.^2; w(score<0.05) = 0;
    if sum(w)<=eps
        peaks = linspace(min(f)+1,max(f)-1,K);
        return;
    end
    w = w/sum(w);
    centres = weightedQuantile(f,w,linspace(0.15,0.85,K));
    centres = centres(:)';
    for iter = 1:60
        D = abs(f-centres);
        [~,lab] = min(D,[],2);
        newC = centres;
        for k = 1:K
            id = lab==k;
            if sum(w(id))>eps
                newC(k) = sum(f(id).*w(id))/sum(w(id));
            end
        end
        newC = sort(newC);
        if max(abs(newC-centres))<1e-4, break; end
        centres = newC;
    end
    D = abs(f-centres); [~,lab] = min(D,[],2);
    peaks = zeros(1,K);
    for k = 1:K
        id = lab==k;
        if ~any(id)
            peaks(k) = centres(k);
        else
            ff = f(id); ss = score(id); [~,mx] = max(ss); peaks(k) = ff(mx);
        end
    end
    peaks = sort(peaks);
end

function q = weightedQuantile(x,w,probs)
    [x,ord] = sort(x(:)); w = w(ord); cw = cumsum(w)/sum(w); q = zeros(size(probs));
    for i = 1:numel(probs)
        idx = find(cw>=probs(i),1,'first');
        if isempty(idx), q(i) = x(end); else, q(i) = x(idx); end
    end
end

function bhz = svmbBoundary(f,curve,pbar,kappa,stab,lp,rp,cfg)
    f = f(:).'; curve = curve(:).'; pbar = pbar(:).'; kappa = kappa(:).'; stab = stab(:).';
    L = lp + cfg.valleyGuardHz; R = rp - cfg.valleyGuardHz;
    if R<=L, bhz = (lp+rp)/2; return; end
    idx = f>=L & f<=R;
    if ~any(idx), bhz = (lp+rp)/2; return; end
    ff = f(idx);
    V = 0.55*normalize01(curve(idx)) + 0.20*normalize01(pbar(idx)) + ...
        0.15*normalize01(kappa(idx)) + 0.10*normalize01(stab(idx));
    V = normalize01(V);
    thr = min(V) + cfg.valleyQuantile*(max(V)-min(V)+eps);
    low = V<=thr;
    if ~any(low)
        [~,ord] = sort(V,'ascend'); low = false(size(V));
        low(ord(1:max(3,round(cfg.lowValleyFallbackFrac*numel(ord))))) = true;
    end
    fLow = ff(low); vLow = V(low);
    mid = (lp+rp)/2; span = max(rp-lp,eps);
    mass = (max(vLow)-vLow+eps).*exp(-cfg.centerBiasStrength*((fLow-mid)./(0.5*span)).^2) ./ ...
           (1+cfg.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));
    if sum(mass)<=eps, bhz = median(fLow); else, bhz = sum(fLow.*mass)/sum(mass); end
    bhz = max(L,min(R,bhz));
end

function b = enforceIncreasingBoundaries(b, fs)
    b = b(:)';
    b(1) = 0;
    b(end) = fs/2;
    for i = 2:numel(b)
        if b(i) <= b(i-1) + 0.25
            b(i) = b(i-1) + 0.25;
        end
    end
    if b(end-1) >= fs/2
        b(end-1) = fs/2 - 0.25;
    end
end

function modes = applyTSGCEWDFilterBank(X, fs, boundariesHz)
    % Smooth tight-frame-like empirical-wavelet filter bank.
    % X: trials x channels x time
    [nTrial, nChan, nT] = size(X);
    K = numel(boundariesHz) - 1;
    modes = zeros(nTrial, nChan, nT, K);

    f = (0:nT-1) * fs / nT;
    fSym = min(f, fs - f);
    tau = 1.50;
    H = buildTightFilters(fSym, boundariesHz, fs, tau);

    for k = 1:K
        mask = H(k,:);
        for r = 1:nTrial
            Xi = squeeze(X(r,:,:));
            Yi = real(ifft(fft(Xi, [], 2) .* mask, [], 2));
            modes(r,:,:,k) = Yi;
        end
    end
end

function H = buildTightFilters(freqFold,b,fs,tau)
    K = numel(b)-1; N = numel(freqFold); U = zeros(K,N);
    for k = 1:K
        if k==1, L = ones(1,N); else, L = smoothRise(freqFold,b(k),tau); end
        if k==K, Rw = ones(1,N); else, Rw = smoothFall(freqFold,b(k+1),tau); end
        U(k,:) = L.*Rw;
    end
    H = U ./ sqrt(sum(U.^2,1)+eps);
    H(:,freqFold<0 | freqFold>fs/2) = 0;
end

function y = smoothRise(f,c,tau)
    y = zeros(size(f)); y(f>=c+tau)=1;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5-0.5*cos(pi*u);
end

function y = smoothFall(f,c,tau)
    y = ones(size(f)); y(f>=c+tau)=0;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5+0.5*cos(pi*u);
end

function csp = trainCSP(X, y, pairs, reg)
    % X: trials x channels x time
    classes = unique(y(:));
    if numel(classes) ~= 2
        error('CSP requires exactly two classes.');
    end
    C1 = meanCovariance(X(y==classes(1),:,:));
    C2 = meanCovariance(X(y==classes(2),:,:));
    nC = size(C1,1);
    C1 = (1-reg)*C1 + reg*eye(nC)/nC;
    C2 = (1-reg)*C2 + reg*eye(nC)/nC;
    Csum = C1 + C2 + reg*eye(nC)/nC;
    [V,D] = eig(C1, Csum);
    [~, order] = sort(diag(D), 'descend');
    V = real(V(:,order));
    pairs = min(pairs, floor(nC/2));
    W = [V(:,1:pairs), V(:,end-pairs+1:end)];
    csp = struct('W', W, 'classes', classes);
end

function C = meanCovariance(X)
    nTrial = size(X,1);
    nChan = size(X,2);
    C = zeros(nChan,nChan);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Ci = Xi * Xi';
        Ci = Ci ./ (trace(Ci) + eps);
        C = C + Ci;
    end
    C = C ./ max(nTrial,1);
end

function F = extractCSPFeatures(X, W)
    nTrial = size(X,1);
    nFeat = size(W,2);
    F = zeros(nTrial, nFeat);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Z = W' * Xi;
        v = var(Z,0,2);
        F(i,:) = log((v ./ (sum(v) + eps)) + eps)';
    end
end

function [Z, mu, sigma] = zscoreTrain(X)
    mu = mean(X, 1);
    sigma = std(X, 0, 1);
    sigma(sigma < 1e-10) = 1;
    Z = (X - mu) ./ sigma;
end

function Z = zscoreApply(X, mu, sigma)
    Z = (X - mu) ./ sigma;
end

function idx = rankFeaturesTstat(X, y, maxFeatures)
    y = y(:);
    cls = unique(y);
    if numel(cls) ~= 2
        idx = 1:min(size(X,2), maxFeatures);
        return;
    end
    X1 = X(y==cls(1),:);
    X2 = X(y==cls(2),:);
    m1 = mean(X1,1); m2 = mean(X2,1);
    v1 = var(X1,0,1); v2 = var(X2,0,1);
    n1 = size(X1,1); n2 = size(X2,1);
    score = abs(m1 - m2) ./ sqrt(v1./max(n1,1) + v2./max(n2,1) + eps);
    [~, order] = sort(score, 'descend');
    cap = min([maxFeatures, size(X,2), max(1, floor(size(X,1)/2))]);
    idx = order(1:cap);
end

function s = extractPositiveClassScore(score, yhat)
    if isempty(score)
        s = double(yhat == 2);
    elseif size(score,2) >= 2
        s = score(:,end);
    else
        s = score(:);
    end
    s = double(s(:));
end

function b = balancedAccuracy(y, yh)
    classes = unique(y(:));
    rec = nan(numel(classes),1);
    for i = 1:numel(classes)
        mask = y == classes(i);
        rec(i) = mean(yh(mask) == classes(i));
    end
    b = mean(rec, 'omitnan');
end

function y = smoothVector(x, win)
    % Robust moving-average smoother used by CS-PMD evidence curves.
    % This local function is included so the script is fully self-contained.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    if nargin < 2 || isempty(win) || ~isfinite(win)
        y = x;
    else
        win = max(1, round(win));
        if win <= 1 || numel(x) <= 2
            y = x;
        else
            if mod(win, 2) == 0
                win = win + 1;
            end
            win = min(win, numel(x));
            if mod(win, 2) == 0
                win = max(1, win - 1);
            end
            if exist('smoothdata', 'file') == 2
                y = smoothdata(x, 'movmean', win);
            else
                pad = floor(win/2);
                xp = [repmat(x(1), 1, pad), x, repmat(x(end), 1, pad)];
                kernel = ones(1, win) / win;
                y = conv(xp, kernel, 'valid');
            end
        end
    end
    if wasColumn
        y = y(:);
    end
end

function y = normalize01(x)
    % Robust min-max normalization to [0, 1].
    % Keeps NaNs out of the scaling calculation and replaces nonfinite output by 0.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    finiteMask = isfinite(x);
    y = zeros(size(x));
    if any(finiteMask)
        xf = x(finiteMask);
        xmin = min(xf);
        xmax = max(xf);
        den = xmax - xmin;
        if den > eps
            y(finiteMask) = (xf - xmin) ./ den;
        else
            y(finiteMask) = 0;
        end
    end
    y(~isfinite(y)) = 0;
    if wasColumn
        y = y(:);
    end
end

function B_setupBioSig(cfg)
% Load only the known official GDF reader and its required rs helper.
root=cfg.paths.BioSig;
assert(isfolder(root),'BioSig root folder not found: %s',root);
accessDir=fullfile(root,'share','matlab','t200_FileAccess');
rsDir=fullfile(root,'share','matlab','t250_ArtifactPreProcessingQualityControl');
assert(isfile(fullfile(accessDir,'sload.m')),'Official sload.m missing: %s',accessDir);
addpath(accessDir,'-end');
if isfile(fullfile(rsDir,'rs.m'))
    addpath(rsDir,'-end');
elseif isempty(which('rs'))
    error('Official BioSig rs.m not found: %s',rsDir);
end
assert(~isempty(which('sload')) && ~isempty(which('rs')),'BioSig GDF dependencies unavailable');
fprintf('BioSig sload ready: %s\\n',which('sload'));
fprintf('BioSig rs ready: %s\\n',which('rs'));
end

function b=C_equalWidthBoundaries(K,fs,cutoff)
assert(K>=2 && cutoff<fs/2,'Invalid K / residual cutoff');
% K signal modes across the same 0--cutoff range. The first 4Hz are
% common-preprocessed away, but this matches the TS-GC-EWD filter support.
interior=linspace(0,cutoff,K+1);
b=[interior fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

function [b,fellBack]=C_psdQuantileBoundaries(Xtrain,fs,K,cfg)
% Only TRAINING EEG is used; boundaries depend on spectral POWER but not
% coherence, trial-stability evidence, or class labels.
fellBack=false;
N=size(Xtrain,3);nfft=max(512,2^nextpow2(N));
f=(0:nfft/2)*fs/nfft;
mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
fb=f(mask);mass=zeros(1,numel(fb));
for i=1:size(Xtrain,1)
    F=fft(squeeze(Xtrain(i,:,:)),nfft,2);
    v=abs(F(:,1:nfft/2+1)).^2;
    mass=mass+sum(v(:,mask),1);
end
mass=max(mass,0)+eps;
cumulative=cumsum(mass)./sum(mass);
edges=zeros(1,K-1);
for ii=1:K-1
    [~,idx]=min(abs(cumulative-ii/K));
    edges(ii)=fb(idx);
end
% Strictly increasing, and no boundary placed at/beyond 40 Hz.
% If quantiles collide due to concentrated peaks, use a documented
% equal-width fall-back for the PSD-only control (no test-set access).
if any(diff([0 edges cfg.residualCutoffHz])<0.5)
    eq=C_equalWidthBoundaries(K,fs,cfg.residualCutoffHz);
    b=eq;fellBack=true;return
end
b=[0 edges cfg.residualCutoffHz fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

function [b,fallBack,anchors]=E_mewtMeanSpectrumBoundaries(Xtrain,cfg)
% Harmonised MEWT adaptation of Sadiq et al. (IEEE Access, 2019):
% shared MEAN CHANNEL MAGNITUDE SPECTRUM + multi-scale spectral peaks.
% No graph, no covariance, no trial stability, no TS-selected anchors.
% Independent training-only discovery; K = 2 fixed a priori for all four.
assert(cfg.EfixedK==2,'This frozen version supports K=2 only');
T=size(Xtrain,3);nfft=max(1024,2^nextpow2(T));
f=(0:nfft/2)*cfg.fs/nfft;mag=zeros(1,numel(f));
for i=1:size(Xtrain,1)
    z=abs(fft(squeeze(Xtrain(i,:,:)),nfft,2));
    mag=mag+mean(z(:,1:numel(f)),1);
end
mag=mag/(size(Xtrain,1)+eps);mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
freq=f(mask);a=mag(mask); a=a/(max(a)+eps);
% Independent power/magnitude-only scale-space evidence; NO TS anchor reuse.
win=[3 7 13];sc=zeros(numel(win),numel(a));
for t=1:numel(win),sc(t,:)=smoothdata(a,'gaussian',win(t));end
track=mean(sc,1);pk=find(track(2:end-1)>track(1:end-2) & ...
    track(2:end-1)>=track(3:end))+1;
fallBack=false;
if ~isempty(pk)
    [~,r]=sort(track(pk),'descend');pk=pk(r);
    chosen=[];
    for i=1:numel(pk)
        if isempty(chosen) || all(abs(freq(pk(i))-freq(chosen))>=cfg.EpeakSeparationHz)
            chosen(end+1)=pk(i); %#ok<AGROW>
        end
        if numel(chosen)==2,break;end
    end
else
    chosen=[];
end
if numel(chosen)~=2
    % Honest disclosed fallback; no inspection of held-out EEG.
    fallBack=true;anchors=[cfg.bandHz(1)+8 cfg.bandHz(2)-8];
    boundary=mean(cfg.bandHz);
else
    anchors=sort(freq(chosen));loc=find(freq>=anchors(1) & freq<=anchors(2));
    [~,j]=min(track(loc));boundary=freq(loc(j));
end
boundary=max(cfg.bandHz(1)+1,min(cfg.bandHz(2)-1,boundary));
b=[0,boundary,cfg.residualCutoffHz,cfg.fs/2];
assert(numel(b)==4 && all(diff(b)>0) && all(isfinite(b)));
end

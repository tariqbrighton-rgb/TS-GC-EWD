function RUN_EXPERIMENT_M_ZERO_SHOT(mode)
% EXPERIMENT M V1: Europe-China cross-cohort motor imagery ZERO-SHOT transfer.
% Source cohort entirely separated from target cohort; no target fitting.
% Prespecified K=2 adaptive, Fixed13, Fixed18 and conventional 8-30Hz CSP.
% MATLAB R2025a. Uses the EXACT source model/loaders from executed L pipeline.
% Usage: RUN_EXPERIMENT_M_ZERO_SHOT('preflight')
%        RUN_EXPERIMENT_M_ZERO_SHOT('pilot')
%        RUN_EXPERIMENT_M_ZERO_SHOT('full')    % ONLY after pilot independent audit
% This script never modifies historical experiments or clean Chinese files.
% The pilot is a SMOKE TEST, NOT a population-level transfer estimate.
if nargin<1||isempty(mode),mode='preflight';end
mode=lower(char(string(mode)));
assert(any(strcmp(mode,{'preflight','pilot','full'})), ...
    'Allowed commands: preflight, pilot, full');
assert(exist('EXPERIMENT_F_CONFIG','file')==2, ...
    'Existing Experiment H/L pipeline folder is not on MATLAB path.');
cfg=EXPERIMENT_F_CONFIG();
B_setupBioSig(cfg);
assert(cfg.fs==100 && isequal(cfg.epochSec,[0.5 3.5]) ...
    && isequal(cfg.bandHz,[4 40]) && cfg.EfixedK==2, ...
    'Unexpected source-locked preprocessing or mode configuration');
cfg.K_signal_range=2;
cfg.numRepeats=1;
cfg.useFeatureSelection=true;
assert(numel(cfg.commonChannels)==7 && cfg.cspPairs==2 && cfg.ridgeLambda>0);
M_preflight(cfg);
if strcmp(mode,'preflight')
    fprintf('\nM PREFLIGHT PASS. Next: RUN_EXPERIMENT_M_ZERO_SHOT(''pilot'')\n');
    return
end
root=fullfile(getenv('USERPROFILE'),'TSGCEWD_RESULTS', ...
    'EXPERIMENT_M_CROSS_COHORT_ZERO_SHOT_V1',upper(mode));
if ~isfolder(root),mkdir(root);end
assert(~isfile(fullfile(root,'M_COMPLETE.flag')), ...
    'This run is already complete. Do not overwrite frozen results.');
M_writeContract(root,cfg,mode);
if strcmp(mode,'pilot')
    plans=struct('Name',{'CHINA_TO_IV2A','IV2A_TO_CHINA'}, ...
        'Source',{'Chinese','IV2a'},'Target',{'IV2a','Chinese'}, ...
        'SourceIDs',{{'S201','S202','S203'},{'A01','A02'}}, ...
        'TargetIDs',{{'A01'},{'S201'}});
else
    cids=M_chineseIDs(cfg);
    aus=arrayfun(@(x)sprintf('A%02d',x),1:9,'UniformOutput',false);
    nl=arrayfun(@num2str,1:55,'UniformOutput',false);
    plans=struct('Name',{'CHINA_TO_IV2A','IV2A_TO_CHINA', ...
        'CHINA_TO_NETHERLANDS','NETHERLANDS_TO_CHINA'}, ...
        'Source',{'Chinese','IV2a','Chinese','Netherlands'}, ...
        'Target',{'IV2a','Chinese','Netherlands','Chinese'}, ...
        'SourceIDs',{cids,aus,cids,nl}, ...
        'TargetIDs',{aus,cids,nl,cids});
end
fprintf('\n========== EXPERIMENT M %s ==========%s\n',upper(mode), ...
    ' (strict source-only training)');
allSummary=cell(0,13);allQC=cell(0,9);
for di=1:numel(plans)
    pl=plans(di);
    assert(~strcmp(pl.Source,pl.Target),'This is not cross-cohort transfer');
    od=fullfile(root,pl.Name);
    if ~isfolder(od),mkdir(od);end
    fprintf('\n----- %s -----\nSOURCE %s (N=%d); TARGET %s (N=%d)\n', ...
        pl.Name,pl.Source,numel(pl.SourceIDs),pl.Target,numel(pl.TargetIDs));
    [Xtr,ytr,sourceAudit]=M_loadSource(pl.Source,pl.SourceIDs,cfg);
    writetable(sourceAudit,fullfile(od,'M_SOURCE_PARTICIPANT_QC.csv'));
    assert(all(ismember(ytr,[1;2])) && numel(unique(ytr))==2);
    fprintf('Source EEG: %d trials, %d left, %d right, seven channels x 300 samples\n', ...
        numel(ytr),nnz(ytr==1),nnz(ytr==2));
    names={'Adaptive','Fixed13','Fixed18','CSP_8_30'};
    mdl=cell(numel(names),1);
    modelRows=cell(numel(names),9);
    for k=1:numel(names)
        fprintf('Training %s using SOURCE ONLY ...\n',names{k});
        mdl{k}=M_fitSource(Xtr,ytr,cfg,names{k});
        modelRows(k,:)={string(pl.Name),string(names{k}), ...
            numel(ytr),nnz(ytr==1),nnz(ytr==2), ...
            mdl{k}.BoundaryHz,mdl{k}.Fallback,mdl{k}.NFeaturesSelected, ...
            string(strjoin(pl.SourceIDs,';'))};
        fprintf('  fitted boundary %.3f Hz, fallback %.0f, selected %d features\n', ...
            mdl{k}.BoundaryHz,mdl{k}.Fallback,mdl{k}.NFeaturesSelected);
    end
    MT=cell2table(modelRows,'VariableNames',{'Direction','Condition','NSourceTrials', ...
        'NSourceLeft','NSourceRight','BoundaryHz','Fallback', ...
        'SelectedFeatures','SourceParticipants'});
    writetable(MT,fullfile(od,'M_SOURCE_FIT_AUDIT.csv'));
    save(fullfile(od,'M_FROZEN_SOURCE_MODELS.mat'),'mdl','cfg','pl', ...
        'names','-v7.3');
    clear Xtr ytr;
    uns=cell(0,9);truth=cell(0,10);sr=cell(0,13);qc=cell(0,9);
    for ti=1:numel(pl.TargetIDs)
        sid=pl.TargetIDs{ti};
        [Xt,yt,fs,T]=B_load(cfg,pl.Target,sid);
        [Xt,yt,T]=B_commonPreprocess(Xt,yt,fs,T,cfg);
        assert(size(Xt,2)==7 && size(Xt,3)==300 && numel(yt)==size(Xt,1));
        assert(all(ismember(yt,[1 2])),'Target class labels not left/right');
        [stratum,originalIDs]=M_targetStratum(pl.Target,T);
        assert(numel(stratum)==numel(yt));
        qc(end+1,:)={string(pl.Name),string(pl.Target),string(sid), ...
            numel(yt),nnz(yt==1),nnz(yt==2),sum(stratum=="CALIBRATION"), ...
            sum(stratum=="FEEDBACK"),string(strjoin(unique(stratum)', ';'))}; %#ok<AGROW>
        for k=1:numel(names)
            [pred,score]=M_predict(mdl{k},Xt,cfg);
            assert(numel(pred)==numel(yt) && all(ismember(pred,[1;2])) && ...
                all(isfinite(score)),'Invalid target predictions');
            for ix=1:numel(yt)
                uns(end+1,:)={string(pl.Name),string(pl.Target),string(sid), ...
                    string(names{k}),ix,double(originalIDs(ix)),string(stratum(ix)), ...
                    pred(ix),score(ix)}; %#ok<AGROW>
                truth(end+1,:)={string(pl.Name),string(pl.Target),string(sid), ...
                    string(names{k}),ix,double(originalIDs(ix)),string(stratum(ix)), ...
                    pred(ix),score(ix),yt(ix)}; %#ok<AGROW>
            end
            groups=unique(["ALL";stratum(:)],'stable');
            if strcmp(pl.Target,'Netherlands')
                groups=[groups;"RUN0";"RUN1";"RUN2";"RUN3"];
            end
            for gg=1:numel(groups)
                name=groups(gg);
                if name=="ALL"
                    sel=true(numel(yt),1);
                elseif startsWith(name,"RUN")
                    runNumber=str2double(extractAfter(name,"RUN"));
                    sel=double(T.Run)==runNumber;
                else
                    sel=stratum==name;
                end
                ythis=yt(sel);pthis=pred(sel);
                if numel(unique(ythis))<2,continue;end
                ba=100*balancedAccuracy(ythis,pthis);
                f1=100*B_macroF1(ythis,pthis);
                sr(end+1,:)={string(pl.Name),string(pl.Source),string(pl.Target), ...
                    string(sid),string(names{k}),string(name),numel(ythis), ...
                    nnz(ythis==1),nnz(ythis==2),ba,f1, ...
                    100*mean(pthis==ythis),mdl{k}.BoundaryHz}; %#ok<AGROW>
                if name=="ALL" || name=="CALIBRATION" || name=="FEEDBACK"
                    fprintf('%s target %-5s %-9s %-12s BA %.2f%% F1 %.2f%% (n=%d)\n', ...
                        pl.Name,sid,names{k},name,ba,f1,numel(ythis));
                end
            end
        end
        clear Xt yt T;
    end
    % A frozen, label-free file is committed BEFORE scoring is written.
    U=cell2table(uns,'VariableNames',{'Direction','TargetDataset', ...
        'TargetSubject','Condition','TrialIndex','OriginalTargetTrialID','TargetStratum', ...
        'PredictedLabel','ClassifierScoreClass2'});
    ufile=fullfile(od,'M_UNSCORED_PREDICTIONS_FROZEN.csv');
    writetable(U,ufile);
    fid=fopen(fullfile(od,'M_UNSCORED_PREDICTIONS_COMMITTED.flag'),'w');
    assert(fid>0,'Could not commit uns cored predictions');
    fprintf(fid,'Committed predictions, target labels were not used in M_fitSource/M_predict.\n');
    fclose(fid);
    assert(isfile(ufile)&&isfile(fullfile(od,'M_UNSCORED_PREDICTIONS_COMMITTED.flag')));
    C=cell2table(truth,'VariableNames',{'Direction','TargetDataset', ...
        'TargetSubject','Condition','TrialIndex','OriginalTargetTrialID','TargetStratum', ...
        'PredictedLabel','ClassifierScoreClass2','TrueLabel'});
    writetable(C,fullfile(od,'M_SCORED_PREDICTIONS.csv'));
    S=cell2table(sr,'VariableNames',{'Direction','SourceDataset','TargetDataset', ...
        'TargetSubject','Condition','TargetStratum','NTargetTrials', ...
        'NLeft','NRight','BalancedAccuracyPercent','MacroF1Percent', ...
        'AccuracyPercent','BoundaryHz'});
    writetable(S,fullfile(od,'M_TARGET_PARTICIPANT_SUMMARY.csv'));
    Q=cell2table(qc,'VariableNames',{'Direction','TargetDataset','TargetSubject', ...
        'NTargetTrials','NLeft','NRight','NCalibration','NFeedback','Strata'});
    writetable(Q,fullfile(od,'M_TARGET_PARTICIPANT_QC.csv'));
    assert(height(U)==height(C),'Frozen/scored row count mismatch');
    assert(isequal(U.PredictedLabel,C.PredictedLabel) && ...
           isequal(U.ClassifierScoreClass2,C.ClassifierScoreClass2), ...
           'Predictions changed between commitment and label scoring');
    allSummary=[allSummary;sr]; %#ok<AGROW>
    allQC=[allQC;qc]; %#ok<AGROW>
end
Sall=cell2table(allSummary,'VariableNames',{'Direction','SourceDataset', ...
    'TargetDataset','TargetSubject','Condition','TargetStratum', ...
    'NTargetTrials','NLeft','NRight','BalancedAccuracyPercent', ...
    'MacroF1Percent','AccuracyPercent','BoundaryHz'});
Qall=cell2table(allQC,'VariableNames',{'Direction','TargetDataset', ...
    'TargetSubject','NTargetTrials','NLeft','NRight', ...
    'NCalibration','NFeedback','Strata'});
writetable(Sall,fullfile(root,'M_ALL_PARTICIPANT_RESULTS.csv'));
writetable(Qall,fullfile(root,'M_ALL_TARGET_QC.csv'));
fid=fopen(fullfile(root,'M_COMPLETE.flag'),'w');assert(fid>0);
fprintf(fid,'Completed %s. DO NOT change choices based on target results.\n',mode);fclose(fid);
fprintf('\n===== EXPERIMENT M %s COMPLETED =====\n',upper(mode));
fprintf('Source->target plans: %d; participant/condition/stratum rows: %d\n', ...
    numel(plans),height(Sall));
fprintf('Output: %s\n',root);
fprintf('PRIMARY: participant-level results ONLY. PILOT is technical, not inferential.\n');
fprintf('WARNING: original Chinese per-trial provenance and cross-site reference differences remain study limitations.\n');
end

function M_preflight(cfg)
assert(exist('fitclinear','file')==2 && exist('edfread','file')==2 && ...
    exist('sopen','file')==2,'MATLAB Stats/EDF/BioSig requirements missing');
assert(isfolder(cfg.paths.Chinese) && isfolder(cfg.paths.IV2a) && ...
    isfolder(cfg.paths.Netherlands) && isfolder(cfg.paths.IV2aLabels), ...
    'Missing one or more cohort folders; run the previous M0 checks');
ids=M_chineseIDs(cfg);
assert(numel(ids)==25,'Expected exactly 25 locally available Chinese files');
allpublished=arrayfun(@(z)sprintf('S%d',z),[201:206,208:217,219:230], ...
    'UniformOutput',false);
assert(numel(allpublished)==28,'Published cohort ID list length mismatch');
missing=setdiff(allpublished,ids);
assert(isequal(sort(missing),sort({'S216','S229','S230'})), ...
    'Chinese cohort changed; investigate BEFORE transfer');
assert(isequal(cfg.commonChannels,{'FC1','FC2','C3','Cz','C4','CP1','CP2'}), ...
    'Seven-channel transfer montage contract changed');
for a=1:9
    sid=sprintf('A%02d',a);
    assert(isfile(fullfile(cfg.paths.IV2a,[sid 'T.gdf'])) && ...
        isfile(fullfile(cfg.paths.IV2a,[sid 'E.gdf'])) && ...
        isfile(fullfile(cfg.paths.IV2aLabels,[sid 'E.mat'])), ...
        'Missing mandatory IV2a recording/official label for %s',sid);
end
fprintf('\n===== M PREFLIGHT: SOURCE/TARGET INPUTS PRESENT =====\n');
fprintf('Chinese: %d subjects (unavailable S216 S229 S230), 25 analysed.\n',numel(ids));
fprintf('Austrian: 9 official T/E GDF recording pairs + E label files.\n');
fprintf('Netherlands: %s\n',cfg.paths.Netherlands);
fprintf('Harmonisation: seven electrodes, 100Hz, 4-40Hz, 0.5-3.5s.\n');
fprintf('CAVEAT: physical reference/montage, individual Chinese source cues not independently replayed.\n');
end

function ids=M_chineseIDs(cfg)
f=dir(fullfile(cfg.paths.Chinese,'S*_MI_left_right_clean.mat'));
ids=cellfun(@(q)regexprep(q,'_MI_left_right_clean.mat$',''), ...
    {f.name},'UniformOutput',false);
ids=sort(ids);
end

function [X,y,Q]=M_loadSource(dataset,ids,cfg)
X=[];y=[];rows=cell(numel(ids),6);
for j=1:numel(ids)
    [xx,yy,fs,T]=B_load(cfg,dataset,ids{j});
    [xx,yy,T]=B_commonPreprocess(xx,yy,fs,T,cfg);
    assert(numel(unique(yy))==2,'Source subject %s missing class',ids{j});
    X=cat(1,X,xx);y=[y;double(yy(:))]; %#ok<AGROW>
    rows(j,:)={string(dataset),string(ids{j}),numel(yy),nnz(yy==1), ...
        nnz(yy==2),fs};
    fprintf('  loaded source %-12s %s: %d trials\n',dataset,ids{j},numel(yy));
end
Q=cell2table(rows,'VariableNames',{'SourceDataset','SourceSubject', ...
    'NTrials','NLeft','NRight','OriginalSampleRate'});
assert(size(X,1)==numel(y) && size(X,2)==7 && size(X,3)==300);
end

function model=M_fitSource(X,y,cfg,name)
assert(size(X,2)==7 && size(X,3)==300 && numel(unique(y))==2);
if strcmp(name,'CSP_8_30')
    boundary=nan;fallback=nan;
    Xf=bandpassEpochs(X,cfg.fs,[8 30]);
    c=trainCSP(Xf,y,cfg.cspPairs,cfg.cspReg);
    F=extractCSPFeatures(Xf,c.W);
    filters={c.W};
else
    if strcmp(name,'Adaptive')
        adapCfg=cfg;adapCfg.K_signal_range=2;
        derived=learnTSGCEWDModel(X,cfg.fs,adapCfg);
        assert(derived.Ksignal==2 && numel(derived.boundariesHz)==4, ...
            'Adaptive model returned unexpected K/boundary count');
        b=derived.boundariesHz;fallback=double(derived.fallbackUsed);
    elseif strcmp(name,'Fixed13')
        b=[0 13 40 cfg.fs/2];fallback=nan;
    elseif strcmp(name,'Fixed18')
        b=[0 18 40 cfg.fs/2];fallback=nan;
    else
        error('Unrecognised frozen condition %s',name);
    end
    boundary=double(b(2));
    assert(all(diff(b)>0) && b(end)==cfg.fs/2);
    modes=applyTSGCEWDFilterBank(X,cfg.fs,b);
    F=zeros(numel(y),8);filters=cell(1,2);
    for m=1:2
        col=(m-1)*4+(1:4);
        ci=trainCSP(squeeze(modes(:,:,:,m)),y,cfg.cspPairs,cfg.cspReg);
        filters{m}=ci.W;
        F(:,col)=extractCSPFeatures(squeeze(modes(:,:,:,m)),ci.W);
    end
end
keep=all(isfinite(F),1) & std(F,0,1)>1e-10;
assert(any(keep),'No valid source features');
Fgood=F(:,keep);
[Z,mu,sigma]=zscoreTrain(Fgood);
indices=1:size(Z,2);
if cfg.useFeatureSelection
    indices=rankFeaturesTstat(Z,y,cfg.maxSelectedFeatures);
end
classifier=fitclinear(Z(:,indices),y(:),'Learner','logistic', ...
    'Regularization','ridge','ClassNames',[1;2],'Lambda',cfg.ridgeLambda);
model=struct('Name',name,'BoundaryHz',boundary, ...
    'Fallback',fallback,'FilterBoundaries',[], ...
    'SpatialFilters',{filters},'FeatureKeep',keep, ...
    'Mu',mu,'Sigma',sigma,'SelectedColumns',indices, ...
    'Classifier',classifier,'NFeaturesSelected',numel(indices), ...
    'NSourceTrials',numel(y),'NSourceClass1',nnz(y==1), ...
    'NSourceClass2',nnz(y==2));
if ~strcmp(name,'CSP_8_30'),model.FilterBoundaries=b;end
end

function [pred,score]=M_predict(model,X,cfg)
assert(size(X,2)==7 && size(X,3)==300);
if strcmp(model.Name,'CSP_8_30')
    Xf=bandpassEpochs(X,cfg.fs,[8 30]);
    F=extractCSPFeatures(Xf,model.SpatialFilters{1});
else
    modes=applyTSGCEWDFilterBank(X,cfg.fs,model.FilterBoundaries);
    F=zeros(size(X,1),8);
    for m=1:2
        col=(m-1)*4+(1:4);
        F(:,col)=extractCSPFeatures(squeeze(modes(:,:,:,m)), ...
            model.SpatialFilters{m});
    end
end
F=F(:,model.FeatureKeep);
bad=~isfinite(F);
if any(bad(:))
    mu=repmat(model.Mu,size(F,1),1);
    F(bad)=mu(bad);
end
Z=zscoreApply(F,model.Mu,model.Sigma);
Z=Z(:,model.SelectedColumns);
assert(all(isfinite(Z(:))),'Target features nonfinite after SOURCE-only transform');
[pred,scores]=predict(model.Classifier,Z);
pred=double(pred(:));
score=extractPositiveClassScore(scores,pred);
assert(all(isfinite(score)),'Nonfinite classifier score');
end

function [group,identity]=M_targetStratum(dataset,T)
n=height(T);group=repmat("ALL",n,1);identity=(1:n)';
if ismember('TrialID',T.Properties.VariableNames)
    identity=double(T.TrialID);
end
if strcmp(dataset,'IV2a')
    assert(ismember('Session',T.Properties.VariableNames));
    group=string(T.Session);
    assert(all(ismember(group,["T","E"])));
    identity=double(T.TrialID);
elseif strcmp(dataset,'Netherlands')
    assert(ismember('Run',T.Properties.VariableNames));
    run=double(T.Run);assert(all(ismember(run,0:3)));
    group=repmat("FEEDBACK",n,1);group(run==0)="CALIBRATION";
    identity=double(T.GlobalTrial);
end
end

function M_writeContract(root,cfg,mode)
fid=fopen(fullfile(root,'M_PRESPECIFIED_CONTRACT.txt'),'w');
assert(fid>0,'Cannot write frozen methodological contract');
fprintf(fid,['EXPERIMENT M V1: retrospective zero-shot cross-cohort transfer\n',...
    'Mode: %s\n',...
    'Target models: NO target-data train, CSP fit, spectral fit, scaling, feature selection or threshold adjustment.\n',...
    'Source: pooled source subjects (all locally available for FULL).\n',...
    'Training and testing from distinct studies/sites, no subject overlap.\n',...
    'Fixed inputs: 7 anatomical nominal channels FC1 FC2 C3 Cz C4 CP1 CP2.\n',...
    'Frequency 100Hz; 4-40Hz Butterworth4 zero-phase per epoch; 0.5-3.5s post-cue.\n',...
    'Target EEG undergoes ONLY fixed per-epoch preprocessing and SOURCE-fitted transformations.\n',...
    'K=2 adaptive TS-GC-EWD source-only CS-PMD/SVMB; controls fixed 13Hz, 18Hz, 8-30Hz CSP.\n',...
    '2 CSP pairs per mode; 8 mode-CSP features; source-only train-feature zscore/selection.\n',...
    'Ridge logistic classifier; lambda=%.12g; RNG seed=%d.\n',...
    'IV2a T+E uses official blinded E-label release; source and target recording membership documented.\n',...
    'Netherlands Run0 CALIBRATION separately from Runs1-3 FEEDBACK.\n',...
    'Chinese 25 locally available subjects; S216 S229 S230 source files unavailable.\n',...
    'Chinese S226-S228 time offsets handled through saved times_sec.\n',...
    'Known limitations: raw-source Chinese label/epoch audit not fully replayed; reference mismatch.\n',...
    'PILOT uses limited source participants; no population inference.\n',...
    'Score predictions only after committed uns cored CSV; NO retrospective model selection.\n'],...
    upper(mode),cfg.ridgeLambda,cfg.rngSeed);
fclose(fid);
end

% ===== EXACT EXPERIMENT L TRAINING ENGINE AND VERIFIED COHORT LOADERS =====

function H_preflight(cfg,names,root)
fprintf('\n=== EXPERIMENT H PREFLIGHT (NO EEG EXECUTED) ===\n');
fprintf('New output root: %s\n',root);
fprintf('Frozen E path: %s\n',cfg.experimentERoot);
assert(cfg.EfixedK==2 && cfg.numRepeats==10 && cfg.numFolds==5 && ...
    cfg.cspPairs==2 && cfg.fs==100 && cfg.ridgeLambda==1e-3 && ...
    isequal(cfg.epochSec,[0.5 3.5]),'Unexpected change from frozen Experiment E');
for j=1:numel(names)
    ds=names{j}; dd=fullfile(cfg.experimentERoot,['E_' ds '_FULL']);
    fprintf('%-12s raw=%d  E-replay=%d  replay-files=%d\n',ds,...
        isfolder(cfg.paths.(ds)),isfolder(dd),numel(dir(fullfile(dd,'*_fold_assignments.csv'))));
end
fprintf('fitclinear: %s\nresample: %s\nfiltfilt: %s\n',...
    which('fitclinear'),which('resample'),which('filtfilt'));
fprintf('EXPECTED: 25 Chinese, 9 IV2a, 5 IVa, 55 Netherlands.\n');
fprintf('If a raw-data folder is missing, edit paths in EXPERIMENT_B_CONFIG.m ONLY.\n');
end

function assignments=H_makeAssignments(y,cfg)
rows=cell(numel(y)*cfg.numRepeats,4);t=0;
for r=1:cfg.numRepeats
    folds=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    for i=1:numel(y),t=t+1;rows(t,:)={r,i,folds(i),y(i)};end
end
assignments=cell2table(rows,'VariableNames',{'Repeat','TrialIndex','Fold','Label'});
end

function [X,y]=H_syntheticEEG(cfg,seed)
% Known planted spectral components, SENSOR-level only, NOT source ground truth.
s=rng; clean=onCleanup(@()rng(s));rng(seed,'twister');
fs=cfg.fs;ns=round(diff(cfg.epochSec)*fs);t=(0:ns-1)/fs;
n=120;c=7;X=zeros(n,c,ns);y=[ones(n/2,1);2*ones(n/2,1)];
y=y(randperm(n));
for i=1:n
    eeg=0.65*randn(c,ns);
    a=2.0; b=2.0;
    % C3 channel 3 / C4 channel 5: deliberately reversed class modulation.
    ampL=a*(1.75*(y(i)==1)+0.65*(y(i)==2));
    ampR=a*(0.65*(y(i)==1)+1.75*(y(i)==2));
    eeg(3,:)=eeg(3,:)+ampL*sin(2*pi*10*t+2*pi*rand);
    eeg(5,:)=eeg(5,:)+ampR*sin(2*pi*10*t+2*pi*rand);
    eeg(4,:)=eeg(4,:)+b*sin(2*pi*21*t+2*pi*rand);
    % A local, jittering interference component at FC1: label independent.
    eeg(1,:)=eeg(1,:)+3.0*sin(2*pi*(27+5*rand)*t+2*pi*rand);
    X(i,:,:)=eeg;
end
X=bandpassEpochs(X,fs,cfg.bandHz);X=X-mean(X,3);
end

function H_writeSubject(root,ds,sid,tag,ft,pt,pm,sub,cfg)
outDir=fullfile(root,['H_' ds '_' tag]);if ~isfolder(outDir),mkdir(outDir);end
stem=[ds '_' sid];flag=fullfile(outDir,[stem '_H_complete.flag']);
lock=fullfile(outDir,'H_configuration.mat');
if isfile(lock)
    L=load(lock,'cfg');assert(isequaln(L.cfg,cfg),'Output contains a different configuration.');
else
    save(lock,'cfg');
end
F_writeComplete(ft,fullfile(outDir,[stem '_H_folds.csv']));
F_writeComplete(pt,fullfile(outDir,[stem '_H_predictions.csv']));
F_writeComplete(pm,fullfile(outDir,[stem '_H_permutations.csv']));
F_writeComplete(sub,fullfile(outDir,[stem '_H_subject_summary.csv']));
fid=fopen(flag,'w');assert(fid>0);fprintf(fid,'H complete %s\n',datestr(now));fclose(fid);
fprintf('Saved %s; mean adaptive BA %.2f%%\n',stem,sub.MeanBA(1));
end

function [foldT,predT,permT,summary]=H_evaluateSubject(X,y,cfg,ds,sid,assignment,baseline,negative)
% ALL THREE boundary conditions: same trial IDs, fold, preprocessing,
% 2 spatial modes + residual, 2 CSP pairs per mode, ridge logistic.
% Fixed 13 Hz and 18 Hz are design controls; they are NOT nested-tuned.
if nargin<8,negative=false;end
assert(size(X,2)==7 && size(X,3)==300);
conds={'Adaptive','Fixed13','Fixed18'};fixedHz=[nan,13,18];
rowF={};rowP={};rowM={};n=size(X,1);
for r=1:cfg.numRepeats
    v=assignment(assignment.Repeat==r,:);
    s=zeros(n,1);s(v.TrialIndex)=v.Fold;
    assert(all(s>0),'Missing held-out fold assignments.');
    for k=1:cfg.numFolds
        tr=find(s~=k);te=find(s==k);ytr=y(tr);yte=y(te);
        assert(isempty(intersect(tr,te)) && numel(unique(ytr))==2);
        if negative
            old=rng;co=onCleanup(@()rng(old));
            rng(cfg.rngSeed+80011+1000*r+31*k,'twister');
            trainY=ytr(randperm(numel(ytr)));clear co;
        else
            trainY=ytr;
        end
        fixedCfg=cfg;fixedCfg.K_signal_range=2;
        adaptive=learnTSGCEWDModel(X(tr,:,:),cfg.fs,fixedCfg);
        assert(adaptive.Ksignal==2 && numel(adaptive.boundariesHz)==4 && ...
            abs(adaptive.boundariesHz(3)-40)<1e-9,'Adaptive K2 structure changed');
        for j=1:numel(conds)
            cond=conds{j};
            if j==1
                b=adaptive.boundariesHz;fallback=double(adaptive.fallbackUsed);
            else
                b=[0 fixedHz(j) cfg.residualCutoffHz cfg.fs/2];
                fallback=nan;  % not applicable to fixed boundaries
            end
            assert(all(diff(b)>0) && b(2)>cfg.bandHz(1) && b(2)<cfg.bandHz(2));
            mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,b);
            mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,b);
            Ftr=zeros(numel(tr),8);Fte=zeros(numel(te),8);
            for mm=1:2
                cols=(mm-1)*4+(1:4);
                csp=trainCSP(squeeze(mtr(:,:,:,mm)),trainY,cfg.cspPairs,cfg.cspReg);
                Ftr(:,cols)=extractCSPFeatures(squeeze(mtr(:,:,:,mm)),csp.W);
                Fte(:,cols)=extractCSPFeatures(squeeze(mte(:,:,:,mm)),csp.W);
            end
            [yh,sc,att]=F_fitExplain(Ftr,trainY,Fte,cfg);
            [yh1,~,~]=F_fitExplain(Ftr(:,1:4),trainY,Fte(:,1:4),cfg);
            [yh2,~,~]=F_fitExplain(Ftr(:,5:8),trainY,Fte(:,5:8),cfg);
            replayDiff=nan;
            if j==1 && ~negative && ~isempty(baseline)
                p=baseline(baseline.Repeat==r & baseline.Fold==k,:);
                [ok,ix]=ismember(te,p.TrialIndex);
                assert(all(ok) && height(p)==numel(te),'Held-out E assignment inconsistent');
                assert(isequal(double(p.TrueLabel(ix)),yte) && ...
                    isequal(double(p.PredictedLabel(ix)),yh),...
                    'Adaptive H IS NOT an exact replay of frozen E; abort.');
                replayDiff=max(abs(double(p.Score(ix))-sc));
                assert(replayDiff<1e-5,'Original E score identity failed');
            end
            BA=100*balancedAccuracy(yte,yh);
            B1=100*balancedAccuracy(yte,yh1);
            B2=100*balancedAccuracy(yte,yh2);
            [permMean,permSD,permNum]=H_permuteBlocks(att,yte,cfg,ds,sid,r,k);
            rowF(end+1,:)={string(ds),string(sid),r,k,string(cond),numel(tr),numel(te), ...
                double(b(2)),fallback,BA,100*mean(yte==yh),B1,B2,...
                BA-B1,BA-B2,permMean(1),permMean(2),...
                mean(abs(att.mode1)),mean(abs(att.mode2)),...
                sum(att.selectedRaw<=4),sum(att.selectedRaw>=5),replayDiff}; %#ok<AGROW>
            for mode=1:2
                rowM(end+1,:)={string(ds),string(sid),r,k,string(cond),mode,...
                    BA,permMean(mode),permSD(mode),permNum}; %#ok<AGROW>
            end
            for ii=1:numel(te)
                rowP(end+1,:)={string(ds),string(sid),r,k,string(cond),te(ii),...
                    yte(ii),yh(ii),yh1(ii),yh2(ii),sc(ii),...
                    att.logit(ii),att.bias,att.mode1(ii),att.mode2(ii),...
                    double(yh(ii)==yte(ii))}; %#ok<AGROW>
            end
            fprintf('%s %s r%02d f%d %-8s BA %.2f%% M1 %.2f M2 %.2f b=%.2f Hz\n',...
                ds,sid,r,k,cond,BA,permMean(1),permMean(2),b(2));
        end
    end
end
foldT=cell2table(rowF,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','NTrain','NTest','BoundaryHz','Fallback','BalancedAccuracy',...
    'Accuracy','Mode1OnlyBA','Mode2OnlyBA','DeltaFullMinusMode1Only',...
    'DeltaFullMinusMode2Only','DropPermuteMode1BA','DropPermuteMode2BA',...
    'MeanAbsMode1Logit','MeanAbsMode2Logit','SelectedMode1Features',...
    'SelectedMode2Features','EReplayMaxScoreDifference'});
predT=cell2table(rowP,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','TrialIndex','TrueLabel','PredictedLabel','Mode1OnlyPredicted',...
    'Mode2OnlyPredicted','Score','TotalLogit','Intercept','Mode1Logit',...
    'Mode2Logit','Correct'});
permT=cell2table(rowM,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','Mode','OriginalBA','MeanPermutedBA','SDPermutedBA','NPermutations'});
rows=cell(numel(conds),13);
for i=1:numel(conds)
    idx=strcmp(string(foldT.Condition),conds{i}); T=foldT(idx,:);
    rows(i,:)={string(ds),string(sid),string(conds{i}),numel(y),height(T),...
        mean(T.BalancedAccuracy),mean(T.Mode1OnlyBA),mean(T.Mode2OnlyBA),...
        mean(T.DropPermuteMode1BA),mean(T.DropPermuteMode2BA),...
        median(T.BoundaryHz),mean(T.Fallback,'omitnan'),...
        mean(T.MeanAbsMode1Logit-T.MeanAbsMode2Logit)};
end
summary=cell2table(rows,'VariableNames',{'Dataset','Subject','Condition','NTrials',...
    'NFolds','MeanBA','MeanMode1OnlyBA','MeanMode2OnlyBA',...
    'MeanDropPermuteMode1BA','MeanDropPermuteMode2BA','MedianBoundaryHz',...
    'FallbackFraction','MeanAbsLogitDifference'});
end

function [drop,stdev,nPerm]=H_permuteBlocks(att,yte,cfg,ds,sid,r,k)
% Frozen-model grouped permutation of held-out CSP features; 64 draws.
% Joint within-mode shuffle; NOT a conditional importance estimator.
nPerm=64;drop=zeros(1,2);stdev=zeros(1,2);
zt=att.Ztest;beta=att.beta(:);bias=att.bias;
orig=ones(numel(yte),1);orig(zt*beta+bias>=0)=2;
base=100*balancedAccuracy(yte,orig);
state=rng;cleanup=onCleanup(@()rng(state));
seed=mod(double(cfg.rngSeed)+1117*r+203*k+31*sum(double(sid))+7*sum(double(ds)),2^31-1);
rng(seed,'twister');
% Same pseudo-random permutation sequence across boundary conditions.
perms=zeros(nPerm,numel(yte));
for j=1:nPerm,perms(j,:)=randperm(numel(yte));end
for mode=1:2
    if mode==1,idx=att.selectedRaw<=4;else,idx=att.selectedRaw>=5;end
    bs=zeros(nPerm,1);
    for j=1:nPerm
        tmp=zt;
        if any(idx),tmp(:,idx)=zt(perms(j,:),idx);end
        yhat=ones(numel(yte),1);yhat(tmp*beta+bias>=0)=2;
        bs(j)=100*balancedAccuracy(yte,yhat);
    end
    drop(mode)=base-mean(bs);stdev(mode)=std(bs);
end
end

function F_preflight(cfg,names)
fprintf('\n=== EXPERIMENT G READ-ONLY PREFLIGHT ===\n');
fprintf('G root: %s\nE baseline: %s\n',cfg.FoutputRoot,cfg.experimentERoot);
fprintf('No MEMD/MVMD decomposition is run by G.\n');
assert(cfg.EfixedK==2 && cfg.cspPairs==2 && cfg.numRepeats==10 && ...
       cfg.numFolds==5 && cfg.fs==100 && isequal(cfg.epochSec,[0.5 3.5]), ...
       'Frozen Experiment E configuration differs from expected F protocol');
assert(cfg.ridgeLambda==1e-3 && cfg.useFeatureSelection && cfg.maxSelectedFeatures==50);
for i=1:numel(names)
    ds=names{i};
    ok=isfolder(cfg.paths.(ds));
    ed=fullfile(cfg.experimentERoot,['E_' ds '_FULL']);
    ix=dir(fullfile(ed,'*_fold_assignments.csv'));
    fprintf('%-12s raw-folder=%d E_FULL=%d assignment-files=%d\n',ds,ok,isfolder(ed),numel(ix));
end
fprintf('fitclinear=%s; resample=%s; filtfilt=%s\n',which('fitclinear'),which('resample'),which('filtfilt'));
fprintf('Check expected 5/25/9/55 completed E subjects before FULL.\n');
end

function [assign,pred]=F_verifyBaselineRecords(faFile,epFile,trialFile,T,y,cfg)
assign=readtable(faFile,'TextType','string');
pred=readtable(epFile,'TextType','string');
Etrial=readtable(trialFile,'TextType','string');
assert(height(Etrial)==height(T),'F source-trial count differs from E');
assert(isequal(string(Etrial.Properties.VariableNames),string(T.Properties.VariableNames)), ...
    'F trial metadata columns differ from original E.');
for j=1:width(T)
    a=T.(T.Properties.VariableNames{j});b=Etrial.(Etrial.Properties.VariableNames{j});
    assert(isequal(string(a),string(b)), 'F source-trial ordering/metadata differs from E.');
end
n=numel(y);repeats=unique(assign.Repeat(:))';
assert(isequal(repeats,1:10),'F: E baseline not complete 10 repeats');
assert(height(assign)==10*n,'F: expected nTrials x 10 assignments');
for r=1:10
    v=assign(assign.Repeat==r,:);
    [ix,ord]=sort(v.TrialIndex); v=v(ord,:);
    assert(isequal(ix(:),(1:n)') && isequal(v.Label(:),y(:)),'Trial IDs/labels differ');
    expected=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    assert(isequal(v.Fold(:),expected(:)),'Frozen E folds differ from original E seed protocol');
end
p=pred(strcmp(string(pred.Method),'TSGCEWD_FixedK2'),:);
assert(height(p)==n*10,'F: incomplete original TS predictions');
assert(all(ismember(unique(p.PredictedLabel),[1 2])) && ...
    all(ismember(unique(p.TrueLabel),[1 2])));
pred=p;
end

function [yhat,sc,att]=F_fitExplain(FtrRaw,ytr,FteRaw,cfg)
% EXACT same preprocessing/selection/fit order as E's trainPredictLogisticTrainOnly.
assert(size(FtrRaw,2)==size(FteRaw,2));nRaw=size(FtrRaw,2);
good=all(isfinite(FtrRaw),1) & std(FtrRaw,0,1)>1e-10;
assert(any(good),'F: no variable finite features');
tr=FtrRaw(:,good);te=FteRaw(:,good);
[tr,mu,sigma]=zscoreTrain(tr);
bad=~isfinite(te);
if any(bad(:)),m=repmat(mu,size(te,1),1);te(bad)=m(bad);end
te=zscoreApply(te,mu,sigma);
select=(1:size(tr,2));
if cfg.useFeatureSelection
    select=rankFeaturesTstat(tr,ytr,cfg.maxSelectedFeatures);
    tr=tr(:,select);te=te(:,select);
end
M=fitclinear(tr,ytr(:),'Learner','logistic','Regularization','ridge',...
    'ClassNames',[1;2],'Lambda',cfg.ridgeLambda);
[yhat,rawScore]=predict(M,te);yhat=double(yhat(:));
sc=extractPositiveClassScore(rawScore,yhat);
beta=double(M.Beta(:)); bias=double(M.Bias);
logits=double(te*beta+bias);
assert(all(isfinite(logits)) && numel(beta)==size(te,2),'F: invalid logits');
% Ridge-logistic signed decision value must predict class 2 at positive sign.
phat=ones(numel(logits),1);phat(logits>=0)=2;
assert(isequal(phat,yhat),'F: logistic orientation or score transform differs');
z=zeros(size(te,1),nRaw); kept=find(good); selectedRaw=kept(select);
z(:,selectedRaw)=te.*reshape(beta,1,[]);
att=struct();att.bias=bias;att.beta=beta;att.selectedRaw=selectedRaw;
att.Ztrain=tr;att.Ztest=te;att.logit=logits;att.probability=1./(1+exp(-max(min(logits,700),-700)));
assert(max(abs(sum(z,2)+bias-logits))<1e-8,'F: attribution additivity failed');
if nRaw==8
    att.mode1=sum(z(:,1:4),2);att.mode2=sum(z(:,5:8),2);
else
    att.mode1=nan(numel(logits),1);att.mode2=nan(numel(logits),1);
end
end

function F_writeComplete(T,filename)
fn=[filename '.partial.csv'];writetable(T,fn);
[ok,msg]=movefile(fn,filename,'f');assert(ok,'F file move failed: %s',msg);
end

function F_consolidate(outDir)
files=dir(fullfile(outDir,'*_F_subject_summary.csv'));
if isempty(files),return;end
parts=cell(numel(files),1);
for j=1:numel(files),parts{j}=readtable(fullfile(files(j).folder,files(j).name),'TextType','string');end
T=vertcat(parts{:});
F_writeComplete(T,fullfile(outDir,'ALL_F_subject_summary.csv'));
fprintf('Saved %d F subject summary rows: %s\n',height(T),outDir);
end

function F_plotSubject(evidence,sp,pt,ds,sid,file)
try
  e=evidence{1,1};
  hf=figure('Visible','off','Color','w','Position',[50,50,1250,750]);
  subplot(2,2,1);hold on;
  plot(e.fHz,e.Power,'LineWidth',1.4);plot(e.fHz,e.Concentration,'LineWidth',1.3);
  plot(e.fHz,e.Stability,'LineWidth',1.3);plot(e.fHz,e.Consensus,'k','LineWidth',1.8);
  xline(e.BoundariesHz(2),'--k','Mode boundary');
  xlabel('Frequency (Hz)');ylabel('Normalised evidence');xlim([4 40]);ylim([0 1.12]);
  legend({'Power','Concentration','Stability','Consensus'},'Location','best');grid on;
  title('Training-fold spectral evidence (R1, F1)');
  subplot(2,2,2);hold on;
  channels={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
  x=[-0.32 0.32 -0.56 0 0.56 -0.34 0.34];
  y=[0.48 0.48 0.08 0.08 0.08 -0.40 -0.40];
  th=linspace(0,2*pi,200);plot(cos(th),sin(th),'k-','LineWidth',1.3);
  plot([-0.12 0 0.12],[0.99 1.12 0.99],'k','LineWidth',1.2);
  for mk=1:2
      slice=sp(sp.Repeat==1 & sp.Fold==1 & sp.Mode==mk,:);
      mag=zeros(1,7);
      for c=1:7
          ix=strcmp(string(slice.Electrode),channels{c});
          mag(c)=mean(slice.AbsoluteScaledCSPActivation(ix));
      end
      for c=1:7
          scatter(x(c)+(mk-1)*0.025,y(c)-(mk-1)*0.025,30+330*mag(c),...
              'filled','MarkerEdgeColor','k','MarkerFaceColor',...
              [double(mk==2),0.30,double(mk==1)]);
      end
  end
  for c=1:7,text(x(c)+0.03,y(c)+0.05,channels{c},'FontSize',8);end
  axis equal;axis([-1.2 1.2 -1.1 1.3]);axis off;
  title('Seven-sensor CSP pattern magnitudes, schematic');
  subplot(2,2,3); p=pt(pt.Repeat==1 & pt.Fold==1,:);
  plot(p.TrialIndex,p.Mode1Logit,'o','MarkerSize',4);hold on;
  plot(p.TrialIndex,p.Mode2Logit,'x','MarkerSize',4);
  xlabel('Held-out trial index');ylabel('Logit contribution');legend('Mode 1','Mode 2');
  grid on;title('Exact classifier contributions');
  subplot(2,2,4); p=pt(pt.Repeat==1 & pt.Fold==1,:);
  scatter(p.Mode1Logit,p.Mode2Logit,26,p.Correct,'filled');xlabel('Mode 1 logit');ylabel('Mode 2 logit');
  title('Decision evidence vs correctness');grid on;
  sgtitle(sprintf('TS-GC-EWD Experiment F | %s %s',ds,sid),'Interpreter','none');
  exportgraphics(hf,file,'Resolution',200);close(hf);
catch ME
    if exist('hf','var') && ishghandle(hf),close(hf);end
    warning('F: optional plot failed for %s %s: %s',ds,sid,ME.message);
end
end

function items=B_subjectList(cfg,ds,pilot)
switch ds
    case 'IVa', items={'aa','al','av','aw','ay'};
    case 'Chinese'
        ff=dir(fullfile(cfg.paths.Chinese,'S*_MI_left_right_clean.mat'));
        assert(~isempty(ff),'No Chinese V3 clean-subject MAT files in %s',cfg.paths.Chinese);
        names=sort({ff.name});items=cellfun(@(s)regexprep(s,'_MI_left_right_clean.mat$',''),names,'UniformOutput',false);
        if ~pilot,assert(numel(items)==25,'Expected 25 clean Chinese subjects; found %d',numel(items));end
    case 'IV2a', items=arrayfun(@(i)sprintf('A%02d',i),1:9,'UniformOutput',false);
    case 'Netherlands',items=arrayfun(@num2str,1:55,'UniformOutput',false);
end
if pilot,items=items(1);end
end

function [X,y,fs,trialinfo]=B_load(cfg,ds,sid)
switch ds
    case 'IVa'
        file=fullfile(cfg.paths.IVa,['data_set_IVa_' sid '.mat']);assert(isfile(file),'Missing %s',file);
        S=load(file);assert(isfield(S,'cnt')&&isfield(S,'mrk')&&isfield(S,'nfo'),'Invalid IVa format');
        fs=double(S.nfo.fs);Xall=double(S.cnt)*0.1;
        labels=B_normalizeLabels(S.nfo.clab); ix=B_findCommon(labels,cfg.commonChannels,['IVa ' sid]);
        pos=double(S.mrk.pos(:));yy=double(S.mrk.y(:));
        assert(numel(pos)==numel(yy),'IVa marker count mismatch');
        valid=isfinite(yy);classes=sort(unique(yy(valid)));assert(numel(classes)==2,'Expected two IVa classes');
        inds=find(valid); nT=round(diff(cfg.epochSec)*fs); X=zeros(numel(inds),numel(ix),nT);good=false(numel(inds),1);
        for j=1:numel(inds)
            t=inds(j); first=pos(t)+round(cfg.epochSec(1)*fs);
            ii=first+(0:nT-1);
            if min(ii)<1 || max(ii)>size(Xall,1),continue;end
            Xi=Xall(ii,ix)';
            if all(isfinite(Xi(:))),X(j,:,:)=Xi;good(j)=true;end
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
        mask=ismember(yy,[1 2]);orig=find(mask);X=xx(mask,ix,goodT);y=yy(mask);
        assert(all(isfinite(X(:))),'Nonfinite samples in selected Chinese epochs; investigate QC provenance');
        trialinfo=table(repmat(string(sid),numel(y),1),orig,y,...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'IV2a'
        lc=cfg;lc.dataDir=cfg.paths.IV2a;lc.labelDir=cfg.paths.IV2aLabels;lc.nEEG=22;lc.fsExpected=250;
        [Xt,yt,Xe,ye,testIDs,record,fs]=loadIV2aBinary(sid,lc);
        X=cat(1,Xt(:,cfg.commonIndexIV2a,:),Xe(:,cfg.commonIndexIV2a,:));
        y=[yt;ye];
        trialinfo=table(repmat(string(sid),numel(y),1),...
            [repmat("T",numel(yt),1);repmat("E",numel(ye),1)],...
            [record.TrainOriginalIDs(:);testIDs(:)],y,...
            'VariableNames',{'Subject','Session','TrialID','OriginalLabel'});
    case 'Netherlands'
        lc=cfg;lc.dataDir=cfg.paths.Netherlands;lc.fsExpected=250;lc.nEEG=16;
        [runs,~]=loadNetherlandsSubject(str2double(sid),lc);
        [X,y,idx]=combineSelectedRuns(runs,0:3);
        X=X(:,cfg.commonIndexNL,:);fs=250;
        trialinfo=table(repmat(string(sid),numel(y),1),idx.Run,idx.OriginalTrial,idx.GlobalTrial,y,...
            'VariableNames',{'Subject','Run','OriginalTrial','GlobalTrial','OriginalLabel'});
    otherwise,error('Unsupported dataset');
end
assert(size(X,1)==numel(y),'EEG label count mismatch');
assert(size(X,2)==numel(cfg.commonChannels),'Harmonised electrodes mismatch');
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

function [F,P,D,A]=E_evaluateSubject(X,y,cfg,ds,subj)
% PRIMARY question: equal-mode, equal-CSP-feature EEG comparison.
% FOUR methods; all fixed at TWO signal modes; all use 4 CSP log-variance
% features per mode, fixed ridge logistic, identical 5-fold 10-repeat splits.
% MEMD/MVMD are run independently on ONE trial at a time: neither a train
% trial nor another held-out trial can influence a target trial's modes.
% MEWT learns mean-spectrum boundaries ONLY on this fold's training data.
% TS learns its complete frozen model ONLY from fold training data.
methods={'TSGCEWD_FixedK2','MEMD_FixedK2','MVMD_FixedK2', ...
    'MEWT_MeanSpectrum_AdaptedK2'};
n=size(X,1); Frows={}; Prows={}; Drows={}; Arows={};
% Label-free, trial-isolated transforms are cacheable across CV folds.
[mm, tMemd, rawMemd]=E_precompute(X,cfg,ds,subj,'MEMD');
[vm, tMvmd, rawMvmd]=E_precompute(X,cfg,ds,subj,'MVMD');
for r=1:cfg.numRepeats
    splits=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    Arows=[Arows;num2cell([repmat(r,n,1),(1:n)',splits,y])]; %#ok<AGROW>
    for k=1:cfg.numFolds
        tr=find(splits~=k);te=find(splits==k);
        assert(isempty(intersect(tr,te)) && numel(tr)+numel(te)==n,'TRAIN/TEST leakage');
        yt=y(tr); yy=y(te);
        % Per-fold fit: no information from te is passed to either learner.
        fixedCfg=cfg; fixedCfg.K_signal_range=2;
        tsT=tic; model=learnTSGCEWDModel(X(tr,:,:),cfg.fs,fixedCfg);
        tsLearnSec=toc(tsT);
        assert(model.Ksignal==2,'Frozen TS fixed K2 failed');
        mewtT=tic; [boundMewt,mewtFallback,mewtPeaks]=E_mewtMeanSpectrumBoundaries(X(tr,:,:),cfg);
        mewtLearnSec=toc(mewtT);
        for j=1:numel(methods)
            method=methods{j}; t=tic;
            switch j
                case 1
                    Mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,model.boundariesHz);
                    Mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,model.boundariesHz);
                    bounds=string(vectorToString(model.boundariesHz));
                    extraModelTime=tsLearnSec; fallback=double(model.fallbackUsed);
                    rawCounts=nan; meanTrialTime=nan;
                case 2
                    Mtr=double(mm(tr,:,:,:));Mte=double(mm(te,:,:,:));
                    bounds="PER-TRIAL MEMD IMFS (frequency-sorted)";
                    extraModelTime=0; fallback=0;
                    rawCounts=mean(rawMemd);meanTrialTime=mean(tMemd);
                case 3
                    Mtr=double(vm(tr,:,:,:));Mte=double(vm(te,:,:,:));
                    bounds="PER-TRIAL MVMD (frequency-sorted)";
                    extraModelTime=0;fallback=0;
                    rawCounts=mean(rawMvmd);meanTrialTime=mean(tMvmd);
                case 4
                    Mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,boundMewt);
                    Mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,boundMewt);
                    bounds=string(vectorToString(boundMewt));
                    extraModelTime=mewtLearnSec;fallback=double(mewtFallback);
                    rawCounts=nan;meanTrialTime=nan;
            end
            mdlK=struct('Ksignal',2);
            [Ftr,Fte,~]=trainExtractModeCSP(Mtr,yt,Mte,mdlK,cfg);
            assert(size(Ftr,2)==8 && size(Fte,2)==8, ...
                'Each method must extract exactly 8 raw features (2 modes x 4 CSP)');
            [yh,sc,nRaw,nSelected,note]=trainPredictLogisticTrainOnly(Ftr,yt,Fte,cfg);
            assert(nRaw==8 && numel(yh)==numel(te),'Feature/held-out counts differ');
            acc=100*mean(yh==yy);ba=100*balancedAccuracy(yy,yh);
            mf=100*B_macroF1(yy,yh); kap=cohenKappa(yy,yh);
            foldDownstreamSec=toc(t);
            Frows(end+1,:)={ds,subj,method,r,k,numel(tr),numel(te), ...
                acc,ba,mf,kap,2,nRaw,nSelected,foldDownstreamSec,extraModelTime, ...
                meanTrialTime,rawCounts,fallback}; %#ok<AGROW>
            Drows(end+1,:)={ds,subj,method,r,k,bounds,string(note), ...
                tsLearnSec,mewtLearnSec,string(vectorToString(mewtPeaks)), ...
                meanTrialTime,rawCounts,fallback}; %#ok<AGROW>
            for v=1:numel(te)
                Prows(end+1,:)={ds,subj,method,r,k,te(v),yy(v),yh(v),double(sc(v))}; %#ok<AGROW>
            end
        end
        fprintf('E %s %s: repeat %d/%d fold %d/%d (4/4 methods)\n', ...
            ds,subj,r,cfg.numRepeats,k,cfg.numFolds);
    end
end
F=cell2table(Frows,'VariableNames',{'Dataset','Subject','Method','Repeat','Fold', ...
    'NTrain','NTest','AccuracyPercent','BalancedAccuracyPercent', ...
    'MacroF1Percent','Kappa','Ksignal','NfeaturesRaw','NfeaturesSelected', ...
    'DownstreamSeconds','FoldModeLearnSeconds','MeanTrialDecompositionSeconds', ...
    'MeanRawIMFCount','Fallback'});
P=cell2table(Prows,'VariableNames',{'Dataset','Subject','Method','Repeat', ...
    'Fold','TrialIndex','TrueLabel','PredictedLabel','Score'});
D=cell2table(Drows,'VariableNames',{'Dataset','Subject','Method','Repeat', ...
    'Fold','BoundariesOrModeAlignment','Note','TSLearnSeconds','MEWTLearnSeconds', ...
    'MEWTPeakAnchors','MeanTrialDecompositionSeconds','MeanRawIMFCount','Fallback'});
A=cell2table(Arows,'VariableNames',{'Repeat','TrialIndex','Fold','Label'});
end

function [modes,elapsed,nraw]=E_precompute(X,cfg,ds,sid,kind)
% Decomposes each trial in total isolation; partially completed transforms
% are checkpointed, without pooling trial information or using labels.
folder=fullfile(cfg.outputRoot,'E_TRIAL_INDEPENDENT_CACHE');
if ~isfolder(folder),mkdir(folder);end
name=sprintf('%s_%s_%s_K%d.mat',ds,sid,kind,cfg.EfixedK);
file=fullfile(folder,name);part=[file '.partial.mat'];
[n,C,T]=size(X);sig=[n C T sum(double(X(:))) sum(double(X(:)).^2)];
if isfile(file)
    z=load(file,'modes','elapsed','nraw','sig','cfgK','kindSaved');
    assert(isequal(size(z.modes),[n C T cfg.EfixedK]) && ...
        isequaln(z.sig,sig) && z.cfgK==cfg.EfixedK && strcmp(z.kindSaved,kind), ...
        'Cached signal/config does not match; STOP. Preserve old outputs.');
    modes=z.modes;elapsed=z.elapsed;nraw=z.nraw;
    fprintf('Loaded unchanged %s per-trial cache for %s_%s\n',kind,ds,sid);
    return
end
modes=zeros(n,C,T,cfg.EfixedK,'single');elapsed=zeros(n,1);nraw=zeros(n,1);
startTrial=1;
if isfile(part)
    z=load(part,'modes','elapsed','nraw','sig','cfgK','kindSaved','lastComplete');
    assert(isequal(size(z.modes),[n C T cfg.EfixedK]) && isequaln(z.sig,sig) && ...
        z.cfgK==cfg.EfixedK && strcmp(z.kindSaved,kind) && ...
        z.lastComplete>=0 && z.lastComplete<n,'Invalid resumable cache; STOP');
    modes=z.modes;elapsed=z.elapsed;nraw=z.nraw;
    startTrial=z.lastComplete+1;
    fprintf('Resuming original %s cache for %s_%s at trial %d\n',kind,ds,sid,startTrial);
end
fprintf('Independent trial-wise %s: %s_%s: %d total trials.\n',kind,ds,sid,n);
for i=startTrial:n
    a=tic;
    signal=squeeze(X(i,:,:));
    try
        switch upper(kind)
            case 'MEMD'
                [q,raw]=E_memsTrial(signal,cfg);
            case 'MVMD'
                [q,raw]=E_mvmdTrial(signal,cfg);
            otherwise,error('Unknown decomposition %s',kind);
        end
    catch ME
        error('E_%s participant %s_%s trial %d failed: %s',kind,ds,sid,i,ME.message);
    end
    assert(isequal(size(q),[C T cfg.EfixedK]) && all(isfinite(q(:))), ...
        'Bad %s dimensions/nonfinite modes on trial %d',kind,i);
    modes(i,:,:,:)=single(q);elapsed(i)=toc(a);nraw(i)=raw;
    if mod(i,20)==0 || i==n
        cfgK=cfg.EfixedK;kindSaved=kind;lastComplete=i;
        save(part,'modes','elapsed','nraw','sig','cfgK','kindSaved','lastComplete','-v7.3');
        fprintf('%s %s_%s: checkpoint %d/%d | cumulative %.1f s\n', ...
            kind,ds,sid,i,n,sum(elapsed(1:i)));
    end
end
[ok,msg]=movefile(part,file,'f');assert(ok,'Cache atomic move failed: %s',msg);
end

function [q,nAll]=E_memsTrial(x,cfg)
% Original Mandic/Rehman MEMD: channel count x #IMFs x #samples.
% x is ONLY one (channels x samples) trial, avoiding transductive pooling.
raw=memd(double(x.'),cfg.EmemdDirections,'stop');
assert(ndims(raw)==3 && size(raw,1)==size(x,1) && size(raw,3)==size(x,2), ...
    'Authentic MEMD return shape unexpectedly changed');
nAll=size(raw,2);assert(nAll-1>=cfg.EfixedK,'MEMD returned fewer than K non-residual IMFs');
% Select the K IMFs with greatest IN-BAND energy, independently per trial.
% Such selection can favor noise; this limitation is prespecified.
vals=zeros(1,nAll-1);cent=zeros(1,nAll-1);
for t=1:nAll-1
    s=squeeze(raw(:,t,:));[vals(t),cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,ord]=sortrows([-vals(:),cent(:)],[1 2]);
keep=ord(1:cfg.EfixedK);[~,a]=sort(cent(keep),'ascend');keep=keep(a);
q=permute(raw(:,keep,:),[1 3 2]);
end

function [q,nAll]=E_mvmdTrial(x,cfg)
% Original MVMD file was MVMD_ver1.m but declared MVMD_new internally.
% In this package it is renamed MVMD_new.m, with identical bytes.
[u,~,~]=MVMD_new(double(x),cfg.EmvmdAlpha,cfg.EmvmdTau, ...
    cfg.EfixedK,cfg.EmvmdDC,cfg.EmvmdInit,cfg.EmvmdTol);
assert(ndims(u)==3 && size(u,1)==cfg.EfixedK && ...
    size(u,2)==size(x,2) && size(u,3)==size(x,1), ...
    'Authentic MVMD return shape unexpectedly changed');
cent=zeros(1,cfg.EfixedK);
for t=1:cfg.EfixedK
    s=squeeze(u(t,:,:)).'; [~,cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,a]=sort(cent,'ascend');
q=permute(u(a,:,:),[3 2 1]);nAll=cfg.EfixedK;
end

function [mass,cent]=E_spectralDescriptor(s,fs,band)
% s: channels x time, original multivariate IMF with no other-trial data
N=size(s,2);sp=abs(fft(s,[],2)).^2;freq=(0:floor(N/2))*fs/N;
sp=sp(:,1:numel(freq));ok=freq>=band(1) & freq<=band(2);
p=sum(sp(:,ok),1);f=freq(ok);mass=sum(p);
if mass<1e-15,cent=mean(band);else,cent=sum(f.*p)/mass;end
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

function order=C_deterministicMethodOrder(n,seed,r,k,ds,subj)
% Locally restore RNG after method randomisation; fold assignments unaffected.
old=rng;cleanup=onCleanup(@()rng(old)); %#ok<NASGU>
key=sum(double(char([ds '_' subj])));
rng(seed+100000+r*1000+k*20+key,'twister');
order=randperm(n);
end

function b=C_equalWidthBoundaries(K,fs,cutoff)
assert(K>=2 && cutoff<fs/2,'Invalid K / residual cutoff');
% K signal modes across the same 0--cutoff range. The first 4Hz are
% common-preprocessed away, but this matches the TS-GC-EWD filter support.
interior=linspace(0,cutoff,K+1);
b=[interior fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

function bands=C_equalWidthBandMatrix(K,bandHz)
edges=linspace(bandHz(1),bandHz(2),K+1);
bands=[edges(1:end-1)' edges(2:end)'];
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

function folds=B_stratifiedFolds(y,K,seed)
% Save and reuse the identical fold assignment for every classifier.
old=rng;cleanup=onCleanup(@()rng(old));rng(seed,'twister');
folds=zeros(numel(y),1);
for cl=[1 2]
    idx=find(y==cl);idx=idx(randperm(numel(idx)));
    for i=1:numel(idx),folds(idx(i))=mod(i-1,K)+1;end
end
end

function f=B_macroF1(y,yhat)
f=zeros(2,1);
for ii=1:2
    tp=sum(y==ii & yhat==ii);fp=sum(y~=ii & yhat==ii);fn=sum(y==ii & yhat~=ii);
    den=2*tp+fp+fn;f(ii)=0;
    if den>0,f(ii)=2*tp/den;end
end
f=mean(f);
end

function B_writeComplete(T,file)
% Write to a temporary file then move to avoid misidentifying partial results.
tmp=[file '.partial'];writetable(T,tmp,'FileType','text','Delimiter',',');movefile(tmp,file,'f');
end
function B_consolidate(folder)
f=dir(fullfile(folder,'*_folds.csv'));T=table();
for i=1:numel(f),Q=readtable(fullfile(f(i).folder,f(i).name));T=[T;Q];end %#ok<AGROW>
if isempty(T),return;end
B_writeComplete(T,fullfile(folder,'ALL_FoldResults.csv'));
subj=unique(string(T.Subject));mtd=unique(string(T.Method));rows={};
for i=1:numel(subj)
 for j=1:numel(mtd)
  s=T(string(T.Subject)==subj(i) & string(T.Method)==mtd(j),:);
  if isempty(s),continue;end
  rows(end+1,:)={char(subj(i)),char(mtd(j)),mean(s.BalancedAccuracyPercent),...
      mean(s.AccuracyPercent),mean(s.MacroF1Percent),mean(s.Kappa),height(s)}; %#ok<AGROW>
 end
end
B_writeComplete(cell2table(rows,'VariableNames',{'Subject','Method','MeanBalancedAccuracyPercent',...
 'MeanAccuracyPercent','MeanMacroF1Percent','MeanKappa','NFolds'}),fullfile(folder,'ALL_SubjectSummary.csv'));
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
function [Ftrain,Ftest] = runBandCSP(Xtrain,Xtest,ytrain,fs,bands,cfg)
    Ftrain=[];Ftest=[];
    for bi=1:size(bands,1)
        Xt=bandpassEpochs(Xtrain,fs,bands(bi,:));
        Xe=bandpassEpochs(Xtest,fs,bands(bi,:));
        mdl=trainCSP(Xt,ytrain,cfg.cspPairs,cfg.cspReg);
        Ft=extractCSPFeatures(Xt,mdl.W);
        Fe=extractCSPFeatures(Xe,mdl.W);
        Ftrain=[Ftrain Ft]; %#ok<AGROW>
        Ftest=[Ftest Fe]; %#ok<AGROW>
    end
end

function T=makeOutputTable(rows,names)
    if isempty(rows)
        T=cell2table(cell(0,numel(names)),'VariableNames',names);
    else
        T=cell2table(rows,'VariableNames',names);
    end
end

function writeOneCSV(rows,names,pathName)
    if isempty(rows)
        fid=fopen(pathName,'w');
        assert(fid~=-1,'Cannot open output: %s',pathName);
        fprintf(fid,'%s\n',strjoin(names,','));
        fclose(fid);
    else
        T=makeOutputTable(rows,names);
        writetable(T,pathName);
    end
end


function [yhat,score,nRaw,nSel,note] = trainPredictLogisticTrainOnly(FtrRaw,ytr,FteRaw,cfg)
    nRaw=size(FtrRaw,2); note='';
    % Strict TRAIN-ONLY determination; do not examine held-out data to retain columns.
    good=all(isfinite(FtrRaw),1) & std(FtrRaw,0,1)>1e-10;
    Ftr=FtrRaw(:,good); Fte=FteRaw(:,good);
    if isempty(Ftr), error('No finite, variable training features.'); end
    [Ftr,mu,sigma]=zscoreTrain(Ftr);
    % Test-set missing values receive the TRAINING mean (z-score zero).
    badTest=~isfinite(Fte);
    if any(badTest(:))
        trainMeans=repmat(mu,size(Fte,1),1);
        Fte(badTest)=trainMeans(badTest);
        note='Nonfinite test values imputed with training means';
    end
    Fte=zscoreApply(Fte,mu,sigma);
    if cfg.useFeatureSelection
        idx=rankFeaturesTstat(Ftr,ytr,cfg.maxSelectedFeatures);
        Ftr=Ftr(:,idx); Fte=Fte(:,idx);
    end
    nSel=size(Ftr,2);
    M=fitclinear(Ftr,ytr(:),'Learner','logistic','Regularization','ridge', ...
        'ClassNames',[1;2], 'Lambda',cfg.ridgeLambda);
    [yhat,rawScore]=predict(M,Fte);
    yhat=double(yhat(:));
    score=extractPositiveClassScore(rawScore,yhat);
end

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

function [Ftr, Fte, names] = trainExtractModeCSP(modesTr, ytr, modesTe, model, cfg)
    Ksig = model.Ksignal;
    Ftr = [];
    Fte = [];
    names = {};
    for k = 1:Ksig
        XkTr = squeeze(modesTr(:,:,:,k));
        XkTe = squeeze(modesTe(:,:,:,k));
        csp = trainCSP(XkTr, ytr, cfg.cspPairs, cfg.cspReg);
        Ft1 = extractCSPFeatures(XkTr, csp.W);
        Ft2 = extractCSPFeatures(XkTe, csp.W);
        Ftr = [Ftr, Ft1]; %#ok<AGROW>
        Fte = [Fte, Ft2]; %#ok<AGROW>
        for j = 1:size(Ft1,2)
            names{end+1} = sprintf('D_Mode%d_CSP%d_LogVar', k, j); %#ok<AGROW>
        end
    end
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

function met = computeMetrics(ytrue, yhat, score)
    ytrue = double(ytrue(:));
    yhat = double(yhat(:));
    met = struct();
    met.Accuracy = mean(ytrue == yhat);
    met.BalancedAccuracy = balancedAccuracy(ytrue, yhat);
    met.Kappa = cohenKappa(ytrue, yhat);
    met.AUC = binaryAUC(ytrue, score, 2);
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

function k = cohenKappa(y, yh)
    classes = unique([y(:); yh(:)]);
    C = zeros(numel(classes));
    for i = 1:numel(classes)
        for j = 1:numel(classes)
            C(i,j) = sum(y == classes(i) & yh == classes(j));
        end
    end
    n = sum(C(:));
    if n == 0, k = NaN; return; end
    po = trace(C) / n;
    pe = sum(sum(C,2) .* sum(C,1)') / (n^2);
    k = (po - pe) / (1 - pe + eps);
end

function auc = binaryAUC(y, score, posClass)
    y = y(:);
    score = score(:);
    ok = isfinite(score);
    y = y(ok); score = score(ok);
    pos = y == posClass;
    nPos = sum(pos); nNeg = sum(~pos);
    if nPos == 0 || nNeg == 0
        auc = NaN;
        return;
    end
    ranks = tiedRankLocal(score);
    auc = (sum(ranks(pos)) - nPos*(nPos+1)/2) / (nPos*nNeg);
end

function r = tiedRankLocal(x)
    [xs, order] = sort(x(:));
    r = zeros(size(x(:)));
    i = 1;
    while i <= numel(xs)
        j = i;
        while j < numel(xs) && xs(j+1) == xs(i)
            j = j + 1;
        end
        r(order(i:j)) = (i + j)/2;
        i = j + 1;
    end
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

function s = vectorToString(v)
    if isempty(v)
        s = '[]';
    else
        s = ['[', sprintf('%.2f ', v), ']'];
        s = strrep(s, ' ]', ']');
    end
end


function B_setupBioSig(cfg)
% Restore ONLY the BioSig dependencies required for GDF reading.
% Never addpath(genpath(BioSig)): its Octave compatibility files shadow
% MATLAB built-ins (filter, all, numel, etc.).
if ~isfield(cfg.paths,'BioSig'), return; end
root=cfg.paths.BioSig;
if ~isfolder(root)
    warning('BioSig folder does not exist: %s',root);
    return;
end

if isempty(which('sload'))
    hits=dir(fullfile(root,'**','sload.m'));
    if isempty(hits)
        warning('Cannot find sload.m under %s',root);
    else
        folders={hits.folder};
        preferred=find(contains(lower(string(folders)),'t200_fileaccess'),1,'first');
        if isempty(preferred),preferred=1;end
        addpath(hits(preferred).folder);
        fprintf('BioSig sload ready (targeted path): %s\n',which('sload'));
    end
end

% sload->sread calls rs(samples,sourceSPR,targetSPR). The Windows
% BioSig C++ distribution may supply sload.m without adding its helper
% functions. Find the OFFICIAL rs.m first; never modify its source.
if isempty(which('rs'))
    rsHits=dir(fullfile(root,'**','rs.m'));
    if ~isempty(rsHits)
        folders={rsHits.folder};
        preferred=find(contains(lower(string(folders)),'t200_fileaccess'),1,'first');
        if isempty(preferred),preferred=1;end
        addpath(rsHits(preferred).folder);
        fprintf('BioSig original rs found: %s\n',which('rs'));
    end
end

% For data with equal source/destination samples-per-record, rs is an
% identity. The bundled safety shim ONLY supports this case; it refuses
% unequal-rate channels instead of silently resampling EEG incorrectly.
if isempty(which('rs'))
    shimDir=fullfile(fileparts(mfilename('fullpath')),'BIOSIG_RS_EQUALRATE_SHIM');
    assert(isfile(fullfile(shimDir,'rs.m')), ...
        'BioSig original rs missing and controlled shim not found.');
    addpath(shimDir);
    fprintf(['BioSig original rs.m not found. Activated EQUAL-RATE-ONLY ' ...
        'rs shim; any unequal-rate channel will STOP with an error.\n']);
end
assert(~isempty(which('rs')),'BioSig resampling helper rs remains unavailable');
end

 

function [permRows,limeRows]=G_explainPredictions(att, yTest, yhat, ds, sid, rep, fold, cfg)
% Grouped held-out permutation in STANDARDISED CSP-feature space; selected
% coordinates within each mode are permuted as one block to preserve their
% within-mode correlation. Exact unchanged F/E fitted model is used.
zt=att.Ztest; ztr=att.Ztrain; beta=att.beta(:); b=att.bias;
assert(size(zt,2)==numel(beta));
original=zt*beta+b;
assert(max(abs(original-att.logit))<1e-9,'G original logit changed');
baseBA=100*balancedAccuracy(yTest,yhat);
seed=mod(double(cfg.rngSeed)+10000*rep+173*fold+31*sum(double(sid))+7*sum(double(ds)),2^31-1);
state=rng; c=onCleanup(@()rng(state));rng(seed,'twister');
nPerm=32; permRows=cell(2,11);
for mode=1:2
    if mode==1,sel=att.selectedRaw<=4; else,sel=att.selectedRaw>=5;end
    permBA=zeros(nPerm,1);
    for it=1:nPerm
        z=zt;
        if any(sel)
            % Permute whole feature block; leave other mode unchanged.
            perm=randperm(size(zt,1));
            z(:,sel)=zt(perm,sel);
        end
        yy=ones(size(yTest));yy(z*beta+b>=0)=2;
        permBA(it)=100*balancedAccuracy(yTest,yy);
    end
    permRows(mode,:)={ds,sid,rep,fold,mode,baseBA,mean(permBA), ...
        baseBA-mean(permBA),std(permBA),nPerm,numel(yTest)};
end
% LIME probability surrogate is explanatory DIAGNOSTIC, not a new classifier.
% The exact SHAP logit terms use training-standardisation mean reference;
% zero-centred training variables make this the standard interventional
% independent-feature linear SHAP baseline (correlations not modelled).
idx=[find(yTest==1,1,'first'),find(yTest==2,1,'first')];
idx=unique(idx(idx>0),'stable');
limeRows=cell(numel(idx),17);ref=mean(ztr,1);
base=b+ref*beta;
for h=1:numel(idx)
    t=idx(h);p=zt(t,:);
    shap=(p-ref).*beta';
    shap1=sum(shap(att.selectedRaw<=4));
    shap2=sum(shap(att.selectedRaw>=5));
    assert(abs(base+shap1+shap2-att.logit(t))<1e-8, 'SHAP additivity failed');
    [r2,loc1,loc2,plocal]=G_LIME(ztr,p,beta,b,att.selectedRaw);
    limeRows(h,:)={ds,sid,rep,fold,t,yTest(t),yhat(t),att.logit(t), ...
        att.probability(t),base,shap1,shap2, ...
        abs(base+shap1+shap2-att.logit(t)),plocal,r2,loc1,loc2};
end
clear c;
end

function [r2,contrib1,contrib2,p0]=G_LIME(trainZ,target,beta,b,rawFeatureIDs)
% LIME-style local weighted ridge model of the original model PROBABILITY.
% Perturbations use training-derived, correlated Gaussian variations in the
% 8-D (or selected) CSP space. They do not represent raw EEG trials.
p=size(trainZ,2); n=360;
S=cov(trainZ,0);if ~isequal(size(S),[p p]), S=eye(p);end
S=(S+S')/2+1e-4*eye(p);
[R,ok]=chol(S,'lower');
if ok~=0
    [V,D]=eig(S);R=V*diag(sqrt(max(real(diag(D)),1e-4)));
end
q=repmat(target,n,1)+0.45*randn(n,p)*R';
X=[ones(n,1),q-target];
logit=q*beta+b;
yprob=1./(1+exp(-max(min(logit,40),-40)));
d2=sum(((q-target).^2),2);
h=max(1,0.75*p);w=exp(-d2/h);
A=X'*(X.*w)+diag([1e-8;repmat(1e-4,p,1)]);
gamma=A\(X'*(w.*yprob));
fitted=X*gamma;
ymean=sum(w.*yprob)/sum(w);
r2=1-sum(w.*(yprob-fitted).^2)/max(eps,sum(w.*(yprob-ymean).^2));
ref=mean(trainZ,1);
effects=(target-ref).*gamma(2:end)';
contrib1=sum(effects(rawFeatureIDs<=4));
contrib2=sum(effects(rawFeatureIDs>=5));
p0=1./(1+exp(-max(min(target*beta+b,40),-40)));
end

function [bandRows,sensorRows]=G_neuroscience(Xtrain,ytrain,modesTrain,ds,sid,r,k,cfg)
% Sensor-level DESCRIPTIVE class contrast, training folds ONLY.
% Not baseline-reference ERD/ERS and not cortical-source localisation.
ch=cfg.commonChannels;
bands=[8 13;13 30];names={'mu_8_13_Hz','beta_13_30_Hz'};
bp=G_bandPower(Xtrain,cfg.fs,bands);
bandRows=cell(14,10);h=0;
for ib=1:2
  for elec=1:7
    h=h+1;
    c1=mean(bp(ytrain==1,elec,ib));c2=mean(bp(ytrain==2,elec,ib));
    bandRows(h,:)={ds,sid,r,k,ch{elec},names{ib},c1,c2,10*log10((c2+eps)/(c1+eps)),numel(ytrain)};
  end
end
sensorRows=cell(14,10);h=0;
for mk=1:2
    M=squeeze(modesTrain(:,:,:,mk));
    for elec=1:7
       h=h+1;
       x1=squeeze(M(ytrain==1,elec,:));x2=squeeze(M(ytrain==2,elec,:));
       c1=mean(x1(:).^2);c2=mean(x2(:).^2);
       sensorRows(h,:)={ds,sid,r,k,mk,ch{elec},c1,c2,10*log10((c2+eps)/(c1+eps)),numel(ytrain)};
    end
end
end

function p=G_bandPower(X,fs,bands)
nTrial=size(X,1);nChan=size(X,2);nT=size(X,3);
p=zeros(nTrial,nChan,size(bands,1));
w=0.5-0.5*cos(2*pi*(0:nT-1)/(nT-1));
ff=(0:floor(nT/2))*fs/nT;
for i=1:nTrial
    xx=squeeze(X(i,:,:)).*repmat(w,nChan,1);
    fftx=fft(xx,[],2);power=abs(fftx(:,1:numel(ff))).^2;
    for b=1:size(bands,1)
        keep=ff>=bands(b,1)&ff<bands(b,2);
        p(i,:,b)=mean(power(:,keep),2)';
    end
end
end

function result=G_modeOverlap(b,ds,sid,r,k)
% Geometric overlap of NOMINAL frequency intervals; not power density.
% Mode 1 [4,boundary], Mode 2 [boundary,40] within evaluated 4-40 Hz.
% b often [0, boundary, residualCutoff, fs/2]
lo=[4,max(4,b(2))];hi=[min(40,b(2)),40];
rg=[8 13;13 30]; names={'mu_8_13_Hz','beta_13_30_Hz'};
result=cell(4,10);row=0;
for m=1:2
  for ib=1:2
    row=row+1;
    frac=max(0,min(hi(m),rg(ib,2))-max(lo(m),rg(ib,1)))/diff(rg(ib,:));
    result(row,:)={ds,sid,r,k,m,lo(m),hi(m),names{ib},frac,b(2)};
  end
end
end

function G_plotSubject(evidence,pt,bands,ds,sid,file)
% Publication-safe diagnostic: actual class-conditional sensor powers,
% no uniform-pattern pseudo-scalp circles and no source-localisation claim.
try
  e=evidence{1,1};
  hf=figure('Visible','off','Color','w','Position',[50 50 1250 830]);
  subplot(2,2,1);hold on;
  plot(e.fHz,e.Power,'LineWidth',1.4);
  plot(e.fHz,e.Concentration,'LineWidth',1.3);
  plot(e.fHz,e.Stability,'LineWidth',1.3);
  plot(e.fHz,e.Consensus,'k','LineWidth',1.6);
  xline(e.BoundariesHz(2),'--k','Fold boundary');
  xlim([4 40]);grid on;
  xlabel('Frequency (Hz)');ylabel('Training-only spectral score');
  title('Spectral evidence and learned partition');
  legend({'Power','Concentration','Stability','Consensus'},'Location','best');
  subplot(2,2,2);
  sl=bands(bands.Repeat==1 & bands.Fold==1,:);
  mu=sl(strcmp(string(sl.Band),'mu_8_13_Hz'),:);
  beta=sl(strcmp(string(sl.Band),'beta_13_30_Hz'),:);
  order={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
  m=zeros(7,2);
  for j=1:7
      ix=strcmp(string(mu.Electrode),order{j});m(j,1)=mu.Class2MinusClass1_dB(ix);
      ix=strcmp(string(beta.Electrode),order{j});m(j,2)=beta.Class2MinusClass1_dB(ix);
  end
  bar(m);yline(0,'k-');
  set(gca,'XTick',1:7,'XTickLabel',order);grid on;
  ylabel('Class 2 / Class 1 post-cue power (dB)');
  title('Measured seven-sensor contrast (training only)');
  legend({'Mu 8-13 Hz','Beta 13-30 Hz'},'Location','best');
  subplot(2,2,3);a=pt(pt.Repeat==1 & pt.Fold==1,:);
  plot(a.TrialIndex,a.Mode1Logit,'o','MarkerSize',5);hold on;
  plot(a.TrialIndex,a.Mode2Logit,'x','MarkerSize',5);grid on;
  xlabel('Held-out trial index');ylabel('Exact additive logit');
  legend({'Mode 1','Mode 2'},'Location','best');
  title('Held-out decision contributions');
  subplot(2,2,4);
  scatter(a.Mode1Logit,a.Mode2Logit,35,a.Correct,'filled');grid on;
  xlabel('Mode 1 exact logit');ylabel('Mode 2 exact logit');
  title('Two-mode evidence vs correctness');
  sgtitle(sprintf('Experiment G | %s %s | repeat 1 fold 1',ds,sid),'Interpreter','none');
  exportgraphics(hf,file,'Resolution',200);close(hf);
catch ME
  if exist('hf','var') && ishghandle(hf),close(hf);end
  warning('G subject plot failed for %s %s: %s',ds,sid,ME.message);
end
end

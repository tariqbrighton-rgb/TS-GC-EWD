%% RUN_BCI_IV2A_ALL9_TSGCEWD_V2_QC.m
% ROYAL SOCIETY TS-GC-EWD PROJECT | 2026-10-10
% TRUE HELD-OUT-SESSION BCI COMPETITION IV DATASET 2a BINARY BENCHMARK
%
% FOUR MODELS, SAME TRIALS PER SUBJECT:
%    1. CSP_8_30                        (4 CSP features, ridge logistic)
%    2. FilterBankCSP_4_40_NoFS        (9 4-Hz bands x 4 CSP features)
%    3. TSGCEWD_FixedK2_ModeCSP        (forced 2 signal modes)
%    4. TSGCEWD_AutoK_ModeCSP          (CS-PMD K in 2:10)
%
% AUTHORITATIVE METHODS: TS-GC-EWD learner, CS-PMD selection, smooth
% empirical-wavelet filters and mode-wise CSP are copied from the
% completed/corrected RUN_CHINESE_MI_ALL25.m archived in the project's
% ROYAL_SOCIETY_TSGCEWD_MATLAB_MASTER_GITHUB_PREP_2026_10_10.zip.
% They have NOT been replaced by bandpower or conventional fixed filters.
%
% IMPORTANT RESEARCH CAVEATS:
% * A01T-A09T train, corresponding A01E-A09E test; NEVER tune on E labels.
% * Binary left-v-right test subset is selected using E's official labels:
%   a prespecified binary-subset benchmark, NOT a blind 4-class prediction.
% * Exclude EOG (channels 23-25), artifact-marked trials, and nonfinite epochs.
% * Nonfinite epochs are REMOVED without imputation, logged by original ID,
%   and the exact same retained trials are supplied to all four methods.
% * Data origin: GDF, 250 Hz. Cue onset T=769/770/771/772, E=783.
% * Analysis epoch [cue+0.5,cue+3.5) sec (750 samples).
% * CSP and FB use bandpass within each epoch. TS uses 4-40Hz bandpass
%   within each epoch, and mode boundaries learned on T only.
% * Source-derived TS model returns CS-PMD coverage fallback details.
% * No MATLAB execution was performed during authoring; VALIDATE OUTPUTS.
%
% REQUIREMENTS: MATLAB R2025a, Statistics & Machine Learning, Signal
% Processing Toolbox, BioSig sload for .gdf. No other decomposition files.
%
% HOW TO RUN:
%   1. Save this file anywhere locally, outside OneDrive if possible.
%   2. Click RUN. Default: ALL NINE. A01 results should match verified smoke.
%   3. Read EpochQC.csv for any nonfinite exclusions before interpretation.
%   4. Upload the resulting Summary.csv, Predictions.csv, Diagnostics.csv,
%      Failures.csv, EpochQC.csv and Results.mat for methodological audit.
%
% OUTPUT: %USERPROFILE%\TSGCEWD_RESULTS\IV2a_TSGCEWD_[A01|ALL9]_<date>

clear; close all; clc;
cfg=struct();

%% ============== CHANGE THIS ONLY AFTER A01 PASSES =============
cfg.subjectIDs = 1:9;                   % Full nine subjects after A01 pilot
% ===============================================================

cfg.dataDir=fullfile(getenv('USERPROFILE'),'EEG_BCI_IV_2a');
cfg.biologicalBandHz=[4 40];            % preserved V3 TS-GC-EWD preprocessing
cfg.standardCSPBandHz=[8 30];
cfg.fbcspBandsHz=[(4:4:36)' (8:4:40)'];   % same as verified smoke
cfg.fsExpected=250;
cfg.nEEG=22;
cfg.epochStartSec=0.5;
cfg.epochEndSec=3.5;
cfg.cspPairs=2;
cfg.cspReg=1e-3;
cfg.useFeatureSelection=true;
cfg.maxSelectedFeatures=50;
cfg.preprocessBandHz=[4 40];
cfg.removeEpochMean=true;
cfg.warnIfNonfiniteDropFractionExceeds=0.10; % quality-control alert

% ORIGINAL, CORRECTED CHINESE V3 TS-GC-EWD / CS-PMD PARAMETERS
cfg.profileName='Loose';
cfg.K_signal_range=2:10;
cfg.minSignalModes=2;
cfg.maxSignalModes=10;
cfg.evidenceBandHz=[4 40];
cfg.residualCutoffHz=40;
cfg.transitionHz=1.50;
cfg.alphaPower=0.65;
cfg.betaCoherence=2.50;
cfg.gammaStability=1.50;
cfg.consensusFloor=0.05;
cfg.consensusSmoothBins=3;
cfg.peakMinDistanceHz=1.50;
cfg.peakAbsThreshold=0.03;
cfg.peakRelativeThreshold=0.05;
cfg.peakLocalPromFrac=0.010;
cfg.modelPenalty=0.04;
cfg.persistenceScales=[1 2 3 4 5 6];
cfg.persistenceMatchHz=2.00;
cfg.persistenceMin=0.20;
cfg.peakQualityMinFrac=0.05;
cfg.peakEnergyCoverage=0.98;
cfg.mergeMinModeWidthHz=1.50;
cfg.mergeWeakPeakRatio=0.18;
cfg.mergeShallowValleyFrac=0.04;
cfg.valleyGuardHz=0.75;
cfg.valleyQuantile=0.30;
cfg.centerBiasStrength=1.20;
cfg.balancePenaltyStrength=0.35;
cfg.lowValleyFallbackFrac=0.35;

if isequal(cfg.subjectIDs,1)
    cohortName='A01';
else
    cohortName='ALL9';
    assert(isequal(cfg.subjectIDs,1:9), ...
        'Full run must use cfg.subjectIDs = 1:9.');
end

cfg.outDir=fullfile(getenv('USERPROFILE'),'TSGCEWD_RESULTS', ...
    ['IV2a_TSGCEWD_' cohortName '_V2_QC_' datestr(now,'yyyymmdd_HHMMSS')]);
if ~isfolder(cfg.outDir), mkdir(cfg.outDir); end
fprintf('\nOUTPUT FOLDER: %s\n',cfg.outDir);

% Add narrow BioSig folders if the earlier MATLAB session path was reset.
if isempty(which('sload'))
    bioRoot=fullfile(getenv('USERPROFILE'),'Downloads', ...
        'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit');
    addpath(fullfile(bioRoot,'share','matlab','t200_FileAccess'));
    addpath(fullfile(bioRoot,'matlab'));
end
assert(~isempty(which('sload')),'BioSig sload not found.');
assert(~isempty(which('fitclinear')),'Statistics toolbox fitclinear not found.');
assert(~isempty(which('filtfilt')),'Signal Processing filtfilt not found.');

methods={'CSP_8_30','FilterBankCSP_4_40_NoFS', ...
    'TSGCEWD_FixedK2_ModeCSP','TSGCEWD_AutoK_ModeCSP'};
summaryRows={}; diagnosticRows={}; predictionRows={}; failureRows={}; qcRows={};

fprintf('\nBCI IV-2a | independent sessions | 4 methods | subject(s): %s\n',mat2str(cfg.subjectIDs));
for subjectNum=cfg.subjectIDs
    subject=sprintf('A%02d',subjectNum);
    fprintf('\n==================== %s ====================\n',subject);
    try
        [XtrRaw,ytr,XteRaw,yte,teTrialID,trialInfo,fs]= ...
            loadIV2aBinary(subject,cfg);
        qcRows=[qcRows; trialInfo.QCRows]; %#ok<AGROW>
        fprintf('QC: dropped nonfinite epochs | T=%d/%d, E=%d/%d\n', ...
            trialInfo.TrainNonfiniteDropped,trialInfo.TrainBinaryArtifactCleanBeforeFinite, ...
            trialInfo.TestNonfiniteDropped,trialInfo.TestBinaryArtifactCleanBeforeFinite);
        fprintf('Clean left/right: train %d (L=%d,R=%d), test %d (L=%d,R=%d)\n', ...
            numel(ytr),sum(ytr==1),sum(ytr==2), ...
            numel(yte),sum(yte==1),sum(yte==2));
    catch ME
        fprintf(2,'FAILED TO LOAD %s: %s\n',subject,ME.message);
        for mi=1:numel(methods)
            failureRows(end+1,:)={subject,methods{mi},getReport(ME,'extended','hyperlinks','off')}; %#ok<SAGROW>
        end
            writeOneCSV(summaryRows, {'Subject','Method','NTrain','NTest', ...
        'TrainLeft','TrainRight','TestLeft','TestRight','NFeaturesRaw', ...
        'NFeaturesSelected','AccuracyPercent','BalancedAccuracyPercent', ...
        'Kappa','AUC','Ksignal','Ktotal','FallbackUsed','RuntimeSec'}, ...
        fullfile(cfg.outDir,'Summary.csv'));
    writeOneCSV(diagnosticRows, {'Subject','Method','Ksignal','Ktotal', ...
        'FallbackUsed','PeakAnchorsHz','BoundariesHz','BoundarySource','Note'}, ...
        fullfile(cfg.outDir,'Diagnostics.csv'));
    writeOneCSV(predictionRows,{'Subject','Method','SubsetIndex', ...
        'OriginalEvaluationTrial','TrueLabel','PredictedLabel','Class2Score'}, ...
        fullfile(cfg.outDir,'Predictions.csv'));
    writeOneCSV(failureRows,{'Subject','Method','ErrorReport'}, ...
        fullfile(cfg.outDir,'Failures.csv'));
    writeOneCSV(qcRows,{'Subject','Session','OriginalTrial','ClassLabel', ...
        'ArtifactFlag','QCStatus','NonfiniteValues','AffectedEEGChannels'}, ...
        fullfile(cfg.outDir,'EpochQC.csv'));
    save(fullfile(cfg.outDir,'Results.mat'),'cfg','summaryRows', ...
        'diagnosticRows','predictionRows','failureRows','qcRows','-v7');

        continue
    end

    % Learn only from labeled T data; E labels only for subset definition/scoring.
    for mi=1:numel(methods)
        method=methods{mi};
        fprintf('\n  METHOD %d/4: %s\n',mi,method);
        t0=tic;
        try
            fallback=NaN; Ksignal=NaN; Ktotal=NaN; boundaries=''; peaks='';
            modeSource=''; nFeatRaw=NaN; nFeatSel=NaN; note='';
            if mi==1
                [Ftr,Fte]=runBandCSP(XtrRaw,XteRaw,ytr,fs, ...
                    cfg.standardCSPBandHz,cfg);
                fitCfg=cfg;
                fitCfg.useFeatureSelection=false;
            elseif mi==2
                [Ftr,Fte]=runBandCSP(XtrRaw,XteRaw,ytr,fs, ...
                    cfg.fbcspBandsHz,cfg);
                fitCfg=cfg;
                fitCfg.useFeatureSelection=false;
            else
                Xtr=bandpassEpochs(XtrRaw,fs,cfg.preprocessBandHz);
                Xte=bandpassEpochs(XteRaw,fs,cfg.preprocessBandHz);
                localCfg=cfg;
                if mi==3
                    localCfg.K_signal_range=2;  % EXACTLY 2 signal anchors
                else
                    localCfg.K_signal_range=2:10; % V3 CS-PMD Auto-K
                end
                model=learnTSGCEWDModel(Xtr,fs,localCfg);
                if mi==3 && model.Ksignal~=2
                    error('Fixed-K2 model selected K=%d, not two.',model.Ksignal);
                end
                Mtr=applyTSGCEWDFilterBank(Xtr,fs,model.boundariesHz);
                Mte=applyTSGCEWDFilterBank(Xte,fs,model.boundariesHz);
                [Ftr,Fte,~]=trainExtractModeCSP(Mtr,ytr,Mte,model,localCfg);
                clear Mtr Mte Xtr Xte
                fitCfg=cfg;
                Ksignal=model.Ksignal;
                Ktotal=model.Ktotal;
                fallback=double(model.fallbackUsed);
                boundaries=vectorToString(model.boundariesHz);
                peaks=vectorToString(model.peakAnchorsHz);
                modeSource=char(model.boundarySource);
            end

            [yhat,score,nFeatRaw,nFeatSel,note]= ...
                trainPredictLogisticTrainOnly(Ftr,ytr,Fte,fitCfg);
            assert(numel(yhat)==numel(yte),'Wrong number of predictions.');
            assert(all(ismember(yhat,[1;2])),'Predictions outside binary classes.');
            met=computeMetrics(yte,yhat,score);
            runtimeSec=toc(t0);
            summaryRows(end+1,:)={subject,method,numel(ytr),numel(yte), ...
                sum(ytr==1),sum(ytr==2),sum(yte==1),sum(yte==2), ...
                nFeatRaw,nFeatSel,100*met.Accuracy,100*met.BalancedAccuracy, ...
                met.Kappa,met.AUC,Ksignal,Ktotal,fallback,runtimeSec}; %#ok<SAGROW>
            diagnosticRows(end+1,:)={subject,method,Ksignal,Ktotal, ...
                fallback,peaks,boundaries,modeSource,note}; %#ok<SAGROW>
            for ii=1:numel(yte)
                predictionRows(end+1,:)={subject,method,ii,teTrialID(ii), ...
                    yte(ii),yhat(ii),score(ii)}; %#ok<SAGROW>
            end
            fprintf('    Accuracy %.2f%% | BA %.2f%% | %.1f sec | Ksignal %g | fallback %g\n', ...
                100*met.Accuracy,100*met.BalancedAccuracy,runtimeSec,Ksignal,fallback);
        catch ME
            fprintf(2,'    FAILED: %s\n',ME.message);
            failureRows(end+1,:)={subject,method,getReport(ME,'extended','hyperlinks','off')}; %#ok<SAGROW>
        end
            writeOneCSV(summaryRows, {'Subject','Method','NTrain','NTest', ...
        'TrainLeft','TrainRight','TestLeft','TestRight','NFeaturesRaw', ...
        'NFeaturesSelected','AccuracyPercent','BalancedAccuracyPercent', ...
        'Kappa','AUC','Ksignal','Ktotal','FallbackUsed','RuntimeSec'}, ...
        fullfile(cfg.outDir,'Summary.csv'));
    writeOneCSV(diagnosticRows, {'Subject','Method','Ksignal','Ktotal', ...
        'FallbackUsed','PeakAnchorsHz','BoundariesHz','BoundarySource','Note'}, ...
        fullfile(cfg.outDir,'Diagnostics.csv'));
    writeOneCSV(predictionRows,{'Subject','Method','SubsetIndex', ...
        'OriginalEvaluationTrial','TrueLabel','PredictedLabel','Class2Score'}, ...
        fullfile(cfg.outDir,'Predictions.csv'));
    writeOneCSV(failureRows,{'Subject','Method','ErrorReport'}, ...
        fullfile(cfg.outDir,'Failures.csv'));
    writeOneCSV(qcRows,{'Subject','Session','OriginalTrial','ClassLabel', ...
        'ArtifactFlag','QCStatus','NonfiniteValues','AffectedEEGChannels'}, ...
        fullfile(cfg.outDir,'EpochQC.csv'));
    save(fullfile(cfg.outDir,'Results.mat'),'cfg','summaryRows', ...
        'diagnosticRows','predictionRows','failureRows','qcRows','-v7');

    end
    fprintf('  FINISHED %s | kept test IDs: %d\n',subject,numel(teTrialID));
    clear XtrRaw XteRaw
end

    writeOneCSV(summaryRows, {'Subject','Method','NTrain','NTest', ...
        'TrainLeft','TrainRight','TestLeft','TestRight','NFeaturesRaw', ...
        'NFeaturesSelected','AccuracyPercent','BalancedAccuracyPercent', ...
        'Kappa','AUC','Ksignal','Ktotal','FallbackUsed','RuntimeSec'}, ...
        fullfile(cfg.outDir,'Summary.csv'));
    writeOneCSV(diagnosticRows, {'Subject','Method','Ksignal','Ktotal', ...
        'FallbackUsed','PeakAnchorsHz','BoundariesHz','BoundarySource','Note'}, ...
        fullfile(cfg.outDir,'Diagnostics.csv'));
    writeOneCSV(predictionRows,{'Subject','Method','SubsetIndex', ...
        'OriginalEvaluationTrial','TrueLabel','PredictedLabel','Class2Score'}, ...
        fullfile(cfg.outDir,'Predictions.csv'));
    writeOneCSV(failureRows,{'Subject','Method','ErrorReport'}, ...
        fullfile(cfg.outDir,'Failures.csv'));
    writeOneCSV(qcRows,{'Subject','Session','OriginalTrial','ClassLabel', ...
        'ArtifactFlag','QCStatus','NonfiniteValues','AffectedEEGChannels'}, ...
        fullfile(cfg.outDir,'EpochQC.csv'));
    save(fullfile(cfg.outDir,'Results.mat'),'cfg','summaryRows', ...
        'diagnosticRows','predictionRows','failureRows','qcRows','-v7');

Summary=makeOutputTable(summaryRows, ...
    {'Subject','Method','NTrain','NTest','TrainLeft','TrainRight','TestLeft','TestRight', ...
    'NFeaturesRaw','NFeaturesSelected','AccuracyPercent','BalancedAccuracyPercent', ...
    'Kappa','AUC','Ksignal','Ktotal','FallbackUsed','RuntimeSec'});
Failures=makeOutputTable(failureRows,{'Subject','Method','ErrorReport'});

% Participant-level aggregate, preserving individual participant as the unit.
methodAggRows={};
for miAgg=1:numel(methods)
    midx=strcmp(Summary.Method,methods{miAgg});
    if ~any(midx), continue; end
    ba=Summary.BalancedAccuracyPercent(midx);
    ac=Summary.AccuracyPercent(midx);
    methodAggRows(end+1,:)={methods{miAgg},numel(ba), ...
        mean(ac),std(ac),mean(ba),std(ba), ...
        median(ba)}; %#ok<SAGROW>
end
MethodSummary=makeOutputTable(methodAggRows, ...
    {'Method','NSubjects','MeanAccuracyPercent','StdAccuracyPercent', ...
    'MeanBalancedAccuracyPercent','StdBalancedAccuracyPercent','MedianBalancedAccuracyPercent'});
writetable(MethodSummary,fullfile(cfg.outDir,'MethodSummary.csv'));

fprintf('\n================= FINAL CHECK =================\n');
disp(Summary);
fprintf('\nSUBJECT-MACRO SUMMARY (descriptive only):\n');
disp(MethodSummary);
if height(Failures)==0 && height(Summary)==numel(cfg.subjectIDs)*numel(methods)
    fprintf('PASS: all %d expected subject-method runs succeeded.\n',height(Summary));
    if isequal(cfg.subjectIDs,1)
        oldCSP=Summary.AccuracyPercent(strcmp(Summary.Method,'CSP_8_30'));
        oldFB=Summary.AccuracyPercent(strcmp(Summary.Method,'FilterBankCSP_4_40_NoFS'));
        fprintf('A01 baseline cross-check: CSP %.4f%% (old 88.6525%%), FB %.4f%% (old 92.1986%%)\n',oldCSP,oldFB);
        if abs(oldCSP-88.6524822695035)>1e-4 || abs(oldFB-92.1985815602837)>1e-4
            warning('Baseline predictions differ from previous A01 smoke test. REVIEW BEFORE ALL9.');
        end
    end
else
    warning('INCOMPLETE: %d/%d successful runs and %d failures. Review Failures.csv.', ...
        height(Summary),numel(cfg.subjectIDs)*numel(methods),height(Failures));
end
fprintf('Results: %s\n',cfg.outDir);
if ispc, winopen(cfg.outDir); end



function [Xtrain,yTrain,Xtest,yTest,keptTestIDs,info,fs] = loadIV2aBinary(subject,cfg)
    % Load BioSig GDFs and align official labels in original trial order.
    % Deterministic unsupervised QC: exclude any artifact-clean binary trial
    % whose required 22-channel EEG epoch contains even one NaN/Inf.
    % Never interpolate/zero-fill missing measurements. Preserve trial IDs.
    trainFile=fullfile(cfg.dataDir,[subject 'T.gdf']);
    testFile=fullfile(cfg.dataDir,[subject 'E.gdf']);
    labFile=fullfile(cfg.dataDir,[subject 'E.mat']);
    assert(isfile(trainFile) && isfile(testFile) && isfile(labFile), ...
        'Missing GDF or MAT for %s',subject);
    [rawTrain,Htrain]=sload(trainFile);
    [rawTest,Htest]=sload(testFile);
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
        bad=~isfinite(Xi);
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
        bad=~isfinite(Xi);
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
    assert(all(isfinite(Xtrain(:))) && all(isfinite(Xtest(:))), ...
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
        'QCRows',{Q});
end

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
        'ClassNames',[1;2]);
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

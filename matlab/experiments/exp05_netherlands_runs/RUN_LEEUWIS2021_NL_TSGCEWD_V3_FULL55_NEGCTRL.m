%% RUN_LEEUWIS2021_NL_TSGCEWD_V3_FULL55_NEGCTRL.m
% Royal Society / NSFC IEC\NSFC\242277 | Leeuwis2021 Netherlands
% REAL four-method comparator using byte-identical method functions from:
% RUN_BCI_IV2A_ALL9_TSGCEWD_V2_QC.m (adapted from corrected Chinese V3).
%
% INITIAL PROTOCOLS (predefined before the first Netherlands pilot):
%   Calib_to_Feedback : TRAIN run0, TEST runs1,2,3 (40 vs 120 candidates).
%   Holdout_Run3      : TRAIN runs0,1,2, TEST run3 (120 vs 40 candidates).
% FOLLOW-UP protocol (added after the first five-participant pilot):
%   FeedbackOnly_Run1Run2_to_Run3: TRAIN runs1,2; TEST run3 (80 vs 40).
% Follow-up time-window sensitivity: 0.5-3.5 s and 1.5-5.0 s.
% These follow-up conditions MUST be labelled exploratory, not pre-registered.
% All evaluations are subject-specific; no cross-subject transfer is claimed.
% Each method gets the same QC-retained trials. Labels of held-out runs
% enter ONLY evaluation/scoring, never model/feature/mode fitting.
% Filtering is applied separately within each extracted epoch; never
% across concatenated trial "EDGE boundary" discontinuities.
%
% 4 METHODS:
%   1 CSP_8_30
%   2 FilterBankCSP_4_40_NoFS (no classical FBCSP feature selection)
%   3 TSGCEWD_FixedK2_ModeCSP
%   4 TSGCEWD_AutoK_ModeCSP
%
% FULL 55-PARTICIPANT COHORT; exploratory analyses because the original
% 5-subject pilot and two-window sensitivity were already inspected.
% This run is NOT external cross-dataset transfer and NOT a test of culture.
% Negative-control window -2.5 to -0.5 s BEFORE the target imagery cue;
% pre-cue decoding may reflect fixed cue order, temporal anticipation,
% audiovisual setup, or a technical/label confound. It is not proof of leakage.
% The 1.5-5.0 s window includes online visual feedback in feedback runs.
% No method parameters, mode-decomposition or classifier math are changed.
%
% Requirements MATLAB R2025a, Signal Processing, Statistics & Machine
% Learning toolboxes. Built-in edfread / edfinfo. No BioSig needed here.
%
% AUTHENTICITY: method-local functions BELOW loader are copied unchanged
% from BCI IV-2a V2 executed runner, not surrogate decomposition methods.
% This script has NOT been executed on user MATLAB while authoring.
%
clear; close all; clc;
cfg=struct();
cfg.subjectIDs=1:55;                       % COMPLETE NETHERLANDS COHORT
cfg.dataDir=fullfile(getenv('USERPROFILE'),'Downloads','nm000327_v1.0.0');
cfg.runIdentifiers=0:3;
cfg.protocolNames={'Calib_to_Feedback','Holdout_Run3','FeedbackOnly_Run1Run2_to_Run3'};
cfg.protocolTrainRuns={[0],[0 1 2],[1 2]};
cfg.protocolTestRuns={[1 2 3],[3],[3]};
cfg.biologicalBandHz=[4 40];
cfg.standardCSPBandHz=[8 30];
cfg.fbcspBandsHz=[(4:4:36)' (8:4:40)'];
cfg.fsExpected=250;
cfg.nEEG=16;
cfg.epochStartSec=0.5;
cfg.epochEndSec=3.5;
% ORIGINAL windows: pilot-informed, not pre-registered. Negative control:
% exploratory audit added after inspection of the two-window five-person pilot.
% These conditions must ALL be reported, not selectively chosen by BA.
cfg.windowNames={'Harmonised_0p5_3p5','SourceNative_1p5_5p0', ...
    'NEGCTRL_PreCue_m2p5_m0p5'};
cfg.windowRangesSec=[0.5 3.5; 1.5 5.0; -2.5 -0.5];
cfg.windowRoles={'MI_AND_FEEDBACK_POSSIBLE', 'MI_WITH_FEEDBACK_EXPOSURE', ...
    'PRE_CUE_NEGATIVE_CONTROL'};
cfg.saveAfterEveryMethod=false;  % checkpoint after EACH SUBJECT instead, faster

cfg.cspPairs=2;
cfg.cspReg=1e-3;
cfg.useFeatureSelection=true;              % ONLY TS-GC-EWD can select
cfg.maxSelectedFeatures=50;
cfg.preprocessBandHz=[4 40];
cfg.removeEpochMean=true;
cfg.warnIfQCdropFractionExceeds=0.10;
cfg.requireEachRun40Trials=true;

% ORIGINAL CORRECTED CHINESE V3 / BCI IV-2a V2 TS-GC-EWD PARAMETERS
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

assert(isfolder(cfg.dataDir), 'Could not find Netherlands dataset directory: %s',cfg.dataDir);
assert(~isempty(which('edfread')) && ~isempty(which('edfinfo')),...
    'MATLAB edfread/edfinfo unavailable.');
assert(~isempty(which('fitclinear')) && ~isempty(which('butter')) && ...
    ~isempty(which('filtfilt')),'Required MATLAB toolboxes unavailable.');
assert(all(ismember(cfg.subjectIDs,1:55)), 'Only participants 1 through 55 exist.');
assert(numel(unique(cfg.subjectIDs))==numel(cfg.subjectIDs),'Duplicate participant IDs.');

if isequal(cfg.subjectIDs,10)
    cohort='SUB10_PILOT';
elseif isequal(cfg.subjectIDs,1:5)
    cohort='SUB1TO5_PILOT';
else
    cohort=sprintf('N%02d',numel(cfg.subjectIDs));
end
cfg.outDir=fullfile(getenv('USERPROFILE'),'TSGCEWD_RESULTS',...
    ['LEEUWIS2021_NL_VALIDATION_' cohort '_' datestr(now,'yyyymmdd_HHMMSS')]);
if ~isfolder(cfg.outDir), mkdir(cfg.outDir); end
fprintf('\nOUTPUT FOLDER: %s\n',cfg.outDir);
fprintf('NETHERLANDS FULL COHORT | participants %s | 3 windows x 3 protocols x 4 methods\n',...
    mat2str(cfg.subjectIDs));
assert(size(cfg.windowRangesSec,1)==numel(cfg.windowNames),...
    'Window names/ranges mismatch.');
for wi=1:numel(cfg.windowNames)
    cfgw=cfg;
    cfgw.epochStartSec=cfg.windowRangesSec(wi,1);
    cfgw.epochEndSec=cfg.windowRangesSec(wi,2);
    cfgw.windowName=cfg.windowNames{wi};
    cfgw.windowRole=cfg.windowRoles{wi};
    cfgw.outDir=fullfile(cfg.outDir,cfgw.windowName);
    if ~isfolder(cfgw.outDir), mkdir(cfgw.outDir); end
    fprintf('\n=================================================\n');
    fprintf('WINDOW %d/%d: %s (%.2f to %.2f seconds)\n',...
        wi,numel(cfg.windowNames),cfgw.windowName,...
        cfgw.epochStartSec,cfgw.epochEndSec);
    fprintf('=================================================\n');
    assert(cfgw.epochStartSec<cfgw.epochEndSec,'Invalid window edges.');
    runLeeuwisForWindow(cfgw);
end
combineWindowResults(cfg);
createCrossWindowComparison(cfg);
fprintf('\nALL WINDOWS FINISHED. Combined results saved in:\n%s\n',cfg.outDir);
if ispc,winopen(cfg.outDir);end

function runLeeuwisForWindow(cfg)
fprintf('NETHERLANDS | %s | participants: %s\n',...
    strjoin(cfg.protocolNames,', '),mat2str(cfg.subjectIDs));
methods={'CSP_8_30','FilterBankCSP_4_40_NoFS',...
    'TSGCEWD_FixedK2_ModeCSP','TSGCEWD_AutoK_ModeCSP'};
namesSummary={'Subject','Protocol','Method','NTrain','NTest',...
    'TrainLeft','TrainRight','TestLeft','TestRight',...
    'NFeaturesRaw','NFeaturesSelected','AccuracyPercent',...
    'BalancedAccuracyPercent','Kappa','AUC','Ksignal','Ktotal',...
    'FallbackUsed','RuntimeSec','OneClassPrediction'};
namesDiag={'Subject','Protocol','Method','Ksignal','Ktotal',...
    'FallbackUsed','PeakAnchorsHz','BoundariesHz',...
    'BoundarySource','Note'};
namesPred={'Subject','Protocol','Method','Run','OriginalTrial',...
    'GlobalTrial','TrueLabel','PredictedLabel','Class2Score'};
namesQC={'Subject','Run','OriginalTrial','GlobalTrial','ClassLabel',...
    'CueSampleZeroBased','QCStatus','NonfiniteValues','CrossedEdge'};
namesFailure={'Subject','Protocol','Method','ErrorReport'};

summaryRows={}; diagnosticRows={}; predictionRows={}; qcRows={}; failureRows={};
signalQCRows={}; cueSequenceRows={};
referenceCueSequences=cell(1,4);

for sid=cfg.subjectIDs
    subject=sprintf('sub-%d',sid);
    fprintf('\n=========== %s ===========\n',subject);
    try
        [runs,subjectQC]=loadNetherlandsSubject(sid,cfg);
        qcRows=[qcRows; subjectQC]; %#ok<AGROW>
        signalQCRows=[signalQCRows; computeSignalQC(runs,subject,cfg.fsExpected)]; %#ok<AGROW>
        for rr=1:4
            seq=char('0' + runs(rr).y(:)');
            if isempty(referenceCueSequences{rr})
                referenceCueSequences{rr}=seq;
            end
            isSame=strcmp(seq,referenceCueSequences{rr});
            cueSequenceRows(end+1,:)={subject,rr-1,numel(seq),...
                sum(runs(rr).y==1),sum(runs(rr).y==2),sum(diff(runs(rr).y)~=0),...
                double(isSame),seq}; %#ok<AGROW>
        end
        writeWindowQC(cfg,signalQCRows,cueSequenceRows);
        for r=1:4
            fprintf('  Run %d: %d retained epochs (L=%d R=%d)\n',...
                r-1,numel(runs(r).y),sum(runs(r).y==1),sum(runs(r).y==2));
        end
    catch ME
        fprintf(2,'SUBJECT LOAD FAILED: %s\n',ME.message);
        for pi=1:numel(cfg.protocolNames)
            for mi=1:numel(methods)
                failureRows(end+1,:)={subject,cfg.protocolNames{pi},...
                    methods{mi},getReport(ME,'extended','hyperlinks','off')}; %#ok<SAGROW>
            end
        end
        saveLeeuwisOutputs(cfg,summaryRows,diagnosticRows,predictionRows,qcRows,failureRows,namesSummary,namesDiag,namesPred,namesQC,namesFailure);
        continue;
    end

    for pi=1:numel(cfg.protocolNames)
        protocol=cfg.protocolNames{pi};
        try
            [XtrRaw,ytr,~]=combineSelectedRuns(runs,cfg.protocolTrainRuns{pi});
            [XteRaw,yte,testTrialInfo]=combineSelectedRuns(runs,cfg.protocolTestRuns{pi});
            assert(~isempty(XtrRaw)&&~isempty(XteRaw),'Empty train or test partition.');
            assert(numel(unique(ytr))==2 && numel(unique(yte))==2, ...
                'Both train/test partitions must contain left and right classes.');
            assert(all(~ismember(cfg.protocolTrainRuns{pi},cfg.protocolTestRuns{pi})), ...
                'RUN LEAKAGE: a run is in both train and test!');
            fprintf('\n  %s: train %d (L=%d R=%d), test %d (L=%d R=%d)\n',...
                protocol,numel(ytr),sum(ytr==1),sum(ytr==2),numel(yte),...
                sum(yte==1),sum(yte==2));
        catch ME
            for mi=1:numel(methods)
                failureRows(end+1,:)={subject,protocol,methods{mi},...
                    getReport(ME,'extended','hyperlinks','off')}; %#ok<SAGROW>
            end
            saveLeeuwisOutputs(cfg,summaryRows,diagnosticRows,predictionRows,qcRows,failureRows,namesSummary,namesDiag,namesPred,namesQC,namesFailure);
            continue;
        end

        for mi=1:numel(methods)
            method=methods{mi};
            t0=tic;
            fprintf('    METHOD %d/4 %s\n',mi,method);
            try
                Ksignal=NaN; Ktotal=NaN; fallback=NaN;
                boundaries=''; peaks=''; modeSource=''; note='';
                if mi==1
                    [Ftr,Fte]=runBandCSP(XtrRaw,XteRaw,ytr,...
                        cfg.fsExpected,cfg.standardCSPBandHz,cfg);
                    fitCfg=cfg; fitCfg.useFeatureSelection=false;
                elseif mi==2
                    [Ftr,Fte]=runBandCSP(XtrRaw,XteRaw,ytr,...
                        cfg.fsExpected,cfg.fbcspBandsHz,cfg);
                    fitCfg=cfg; fitCfg.useFeatureSelection=false;
                else
                    Xtr=bandpassEpochs(XtrRaw,cfg.fsExpected,cfg.preprocessBandHz);
                    Xte=bandpassEpochs(XteRaw,cfg.fsExpected,cfg.preprocessBandHz);
                    localCfg=cfg;
                    if mi==3
                        localCfg.K_signal_range=2;
                    else
                        localCfg.K_signal_range=2:10;
                    end
                    model=learnTSGCEWDModel(Xtr,cfg.fsExpected,localCfg);
                    if mi==3
                        assert(model.Ksignal==2,...
                            'Fixed-K2 model selected K=%d instead of 2.',model.Ksignal);
                    end
                    Mtr=applyTSGCEWDFilterBank(Xtr,cfg.fsExpected,model.boundariesHz);
                    Mte=applyTSGCEWDFilterBank(Xte,cfg.fsExpected,model.boundariesHz);
                    [Ftr,Fte,~]=trainExtractModeCSP(Mtr,ytr,Mte,model,localCfg);
                    clear Xtr Xte Mtr Mte
                    fitCfg=cfg;
                    Ksignal=model.Ksignal; Ktotal=model.Ktotal;
                    fallback=double(model.fallbackUsed);
                    peaks=vectorToString(model.peakAnchorsHz);
                    boundaries=vectorToString(model.boundariesHz);
                    modeSource=char(model.boundarySource);
                end
                [yhat,score,nFeatRaw,nFeatSelected,note]=...
                    trainPredictLogisticTrainOnly(Ftr,ytr,Fte,fitCfg);
                met=computeMetrics(yte,yhat,score);
                oneClassFlag=double(numel(unique(yhat))==1);
                if oneClassFlag
                    fprintf('      QC WARNING: predicted only one class!\n');
                end
                runtimeSec=toc(t0);
                summaryRows(end+1,:)={subject,protocol,method,numel(ytr),numel(yte),...
                    sum(ytr==1),sum(ytr==2),sum(yte==1),sum(yte==2),...
                    nFeatRaw,nFeatSelected,100*met.Accuracy,100*met.BalancedAccuracy,...
                    met.Kappa,met.AUC,Ksignal,Ktotal,fallback,runtimeSec,oneClassFlag}; %#ok<SAGROW>
                diagnosticRows(end+1,:)={subject,protocol,method,Ksignal,Ktotal,...
                    fallback,peaks,boundaries,modeSource,note}; %#ok<SAGROW>
                for it=1:numel(yte)
                    predictionRows(end+1,:)={subject,protocol,method,...
                        testTrialInfo.Run(it),testTrialInfo.OriginalTrial(it),...
                        testTrialInfo.GlobalTrial(it),yte(it),yhat(it),score(it)}; %#ok<SAGROW>
                end
                fprintf('      Acc %.2f%% | BA %.2f%% | K %g | fallback %g | %.1fs\n',...
                    100*met.Accuracy,100*met.BalancedAccuracy,Ksignal,...
                    fallback,runtimeSec);
            catch ME
                fprintf(2,'      FAILED %s: %s\n',method,ME.message);
                failureRows(end+1,:)={subject,protocol,method,...
                    getReport(ME,'extended','hyperlinks','off')}; %#ok<SAGROW>
            end
            if cfg.saveAfterEveryMethod
                saveLeeuwisOutputs(cfg,summaryRows,diagnosticRows,predictionRows,qcRows,failureRows,namesSummary,namesDiag,namesPred,namesQC,namesFailure);
            end
        end
    end
    % Full-cohort checkpoint after every participant. Existing output CSV
    % and MAT result structures are preserved exactly.
    saveLeeuwisOutputs(cfg,summaryRows,diagnosticRows,predictionRows,qcRows,failureRows,namesSummary,namesDiag,namesPred,namesQC,namesFailure);
end

Summary=makeOutputTable(summaryRows,namesSummary);
Failures=makeOutputTable(failureRows,namesFailure);

aggRows={};
for pi=1:numel(cfg.protocolNames)
    for mi=1:numel(methods)
        idx=strcmp(Summary.Protocol,cfg.protocolNames{pi}) & ...
            strcmp(Summary.Method,methods{mi});
        if ~any(idx), continue; end
        ba=Summary.BalancedAccuracyPercent(idx);
        acc=Summary.AccuracyPercent(idx);
        aggRows(end+1,:)={cfg.protocolNames{pi},methods{mi},sum(idx),...
            mean(acc),std(acc),mean(ba),std(ba),median(ba)}; %#ok<SAGROW>
    end
end
MethodSummary=makeOutputTable(aggRows,...
    {'Protocol','Method','NSubjects','MeanAccuracyPercent','StdAccuracyPercent',...
    'MeanBalancedAccuracyPercent','StdBalancedAccuracyPercent',...
    'MedianBalancedAccuracyPercent'});
writetable(MethodSummary,fullfile(cfg.outDir,'MethodSummary.csv'));

fprintf('\n================ FINAL SUMMARY ================\n');
disp(Summary);
fprintf('\n');
disp(MethodSummary);

expected=numel(cfg.subjectIDs)*numel(cfg.protocolNames)*numel(methods);
if isempty(failureRows) && height(Summary)==expected
    fprintf('PASS: all %d subject-protocol-method evaluations succeeded.\n',expected);
else
    warning('INCOMPLETE: %d/%d results, %d failures; see Failures.csv.',...
        height(Summary),expected,height(Failures));
end
fprintf('Output folder: %s\n',cfg.outDir);
end % runLeeuwisForWindow


function rows=computeSignalQC(runs,subject,fs)
% Descriptive, unsupervised signal QC only; physical units remain as stored
% in EDF. No thresholds are learned from held-out data and no data are excluded.
    rows={};
    for ir=1:numel(runs)
        rr=runs(ir);
        nTrial=size(rr.X,1);
        if nTrial==0, continue; end
        rmsVals=zeros(nTrial,1);
        medianSd=zeros(nTrial,1);
        fracMu=zeros(nTrial,1);
        fracBeta=zeros(nTrial,1);
        flatTrials=0;
        nTime=size(rr.X,3);
        nfft=2^nextpow2(nTime);
        f=(0:nfft/2)*fs/nfft;
        maskTotal=(f>=4 & f<=40);
        maskMu=(f>=8 & f<13);
        maskBeta=(f>=13 & f<=30);
        for t=1:nTrial
            e=squeeze(rr.X(t,:,:));         % channels x samples
            sd=std(e,0,2);
            medianSd(t)=median(sd);
            rmsVals(t)=sqrt(mean(e(:).^2));
            flatTrials=flatTrials+double(any(sd<=max(1e-12,median(sd)*1e-6)));
            fftPos=fft(e,nfft,2);
            P=mean(abs(fftPos(:,1:nfft/2+1)).^2,1);
            den=sum(P(maskTotal))+eps;
            fracMu(t)=sum(P(maskMu))/den;
            fracBeta(t)=sum(P(maskBeta))/den;
        end
        rows(end+1,:)={subject,rr.Run,nTrial,...
            median(rmsVals),median(medianSd),...
            median(fracMu),median(fracBeta),flatTrials}; %#ok<AGROW>
    end
end

function writeWindowQC(cfg,signalRows,sequenceRows)
    signames={'Subject','Run','NValidEpochs','MedianEpochRMS_EDFUnits',...
        'MedianChannelSD_EDFUnits','Median8to13HzPowerFractionOf4to40',...
        'Median13to30HzPowerFractionOf4to40','TrialsWithNearFlatChannel'};
    seqnames={'Subject','Run','NLabels','NLeft','NRight',...
        'ClassTransitions','MatchesFirstSubjectCueOrder','CueOrder12'};
    writeOneCSV(signalRows,signames,fullfile(cfg.outDir,'SignalQC.csv'));
    writeOneCSV(sequenceRows,seqnames,fullfile(cfg.outDir,'CueSequenceQC.csv'));
end

function combineWindowResults(cfg)
% Combined results preserve the window and never pick a best-performing one.
    fnames={'Summary.csv','MethodSummary.csv','Diagnostics.csv',...
        'SignalQC.csv','CueSequenceQC.csv','EpochQC.csv','Failures.csv'};
    combined={'AcrossWindows_Summary.csv','AcrossWindows_MethodSummary.csv',...
        'AcrossWindows_Diagnostics.csv','AcrossWindows_SignalQC.csv',...
        'AcrossWindows_CueSequenceQC.csv','AcrossWindows_EpochQC.csv',...
        'AcrossWindows_Failures.csv'};
    for fi=1:numel(fnames)
        TAll=table();
        for wi=1:numel(cfg.windowNames)
            pathName=fullfile(cfg.outDir,cfg.windowNames{wi},fnames{fi});
            if ~isfile(pathName),continue;end
            T=readtable(pathName,'TextType','string');
            T.Window=repmat(string(cfg.windowNames{wi}),height(T),1);
            T=[T(:,end), T(:,1:end-1)];
            if isempty(TAll)
                TAll=T;
            else
                TAll=[TAll;T]; %#ok<AGROW>
            end
        end
        if ~isempty(TAll)
            writetable(TAll,fullfile(cfg.outDir,combined{fi}));
        end
    end
end

function createCrossWindowComparison(cfg)
% SUBJECT-wise descriptive audit. DOES NOT select a best window or tune K.
% Pre-cue accuracy above chance is a confound SCREEN, not a leak diagnosis.
    src=fullfile(cfg.outDir,'AcrossWindows_Summary.csv');
    if ~isfile(src), return; end
    T=readtable(src,'TextType','string');
    if height(T)==0, return; end
    subs=unique(string(T.Subject),'stable');
    prots=string(cfg.protocolNames);
    mets=unique(string(T.Method),'stable');
    rows={};
    for si=1:numel(subs)
        for pi=1:numel(prots)
            for mi=1:numel(mets)
                b=NaN(1,numel(cfg.windowNames));
                nte=NaN(1,numel(cfg.windowNames));
                ntr=NaN(1,numel(cfg.windowNames));
                k=NaN(1,numel(cfg.windowNames));
                for wi=1:numel(cfg.windowNames)
                    idx=string(T.Subject)==subs(si) & ...
                        string(T.Protocol)==prots(pi) & ...
                        string(T.Method)==mets(mi) & ...
                        string(T.Window)==string(cfg.windowNames{wi});
                    if sum(idx)==1
                        b(wi)=T.BalancedAccuracyPercent(idx);
                        nte(wi)=T.NTest(idx);
                        ntr(wi)=T.NTrain(idx);
                        k(wi)=T.Ksignal(idx);
                    end
                end
                matched=double(all(isfinite(nte)) && ...
                    all(nte==nte(1)) && all(ntr==ntr(1)));
                % If not matched, comparison is descriptive only and must
                % not be interpreted as an identical-trial contrast.
                rows(end+1,:)={char(subs(si)),char(prots(pi)),char(mets(mi)),...
                    b(1),b(2),b(3),b(1)-b(3),b(2)-b(3),...
                    nte(1),nte(2),nte(3),matched,k(1),k(2),k(3)}; %#ok<AGROW>
            end
        end
    end
    names={'Subject','Protocol','Method',...
        'BalancedAccuracy_HarmonisedPct','BalancedAccuracy_SourceNativePct',...
        'BalancedAccuracy_PreCueNegCtrlPct',...
        'HarmonisedMinusPreCuePP','SourceNativeMinusPreCuePP',...
        'NTest_Harmonised','NTest_SourceNative','NTest_PreCue',...
        'TrainAndTestCountsMatched','Ksignal_Harmonised',...
        'Ksignal_SourceNative','Ksignal_PreCue'};
    writeOneCSV(rows,names,fullfile(cfg.outDir,'AcrossWindows_NegativeControlComparison.csv'));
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
                nBad=sum(~isfinite(epoch(:)));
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

function saveLeeuwisOutputs(cfg,summaryRows,diagRows,predRows,qcRows,failRows,...
        namesSummary,namesDiag,namesPred,namesQC,namesFailure)
    writeOneCSV(summaryRows,namesSummary,fullfile(cfg.outDir,'Summary.csv'));
    writeOneCSV(diagRows,namesDiag,fullfile(cfg.outDir,'Diagnostics.csv'));
    writeOneCSV(predRows,namesPred,fullfile(cfg.outDir,'Predictions.csv'));
    writeOneCSV(qcRows,namesQC,fullfile(cfg.outDir,'EpochQC.csv'));
    writeOneCSV(failRows,namesFailure,fullfile(cfg.outDir,'Failures.csv'));
    save(fullfile(cfg.outDir,'Results.mat'),'cfg','summaryRows','diagRows',...
        'predRows','qcRows','failRows','-v7');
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

%% RUN_CHINESE_MI_ALL25.m
% SOURCE RECOVERY: V3 saves safely to short local path; V2 scientific reconstruction;
% changes: aligned sorted peak-quality values and crop-before-filter. The original source is preserved.
%
% IMPORTANT: This is a NEW verification script, NOT the LOST original main_12 script.
% The original numerical results are preserved and must NOT be overwritten.
% Exact reproduction has not been demonstrated. MATLAB execution not available
% in the preparation environment. Treat any rerun as an independently tested
% replication and compare fold-by-fold with the original FoldResults.csv.
%
% Data: Chinese MI clean subject MAT files (25 subjects, 59 channels), 512 Hz.
% Protocol: Loose Auto-K; D_ModeWiseCSP; Logistic; 5 repeats x 5 folds;
% 20 motor-region channels; fixed preprocessing band 4-40 Hz.
% Windows: W1 0-4, W2 0-2, W3 0.5-2.5, W4 0.5-3.5, W5 1-3.5 sec.
%
% REPAIRED DATA-LEAKAGE ISSUE: feature validity is determined using TRAIN data
% ONLY. The original main_11 tested finiteness of the held-out set when choosing
% retained features. That decision rule is not used here. Nonfinite TEST values
% are replaced with training-derived feature means (never with test statistics).
%
% HOW TO RUN:
%   1. Data directory is preconfigured to the complete user-provided path below.
%   2. Keep all 25 clean subject MAT files available locally.
%   3. FULL RUN: all 25 subjects, five windows, five repeats, five folds.
%   4. Run the script (requires MATLAB Statistics + Signal Processing toolboxes).
% The output is a NEW short LOCAL folder under USERPROFILE\TSGCEWD_RESULTS; originals intact.

clear; close all; clc;
cfg = struct();
cfg.quickTest = false;                    % Full 25-subject run; historical results remain untouched
cfg.dataDir = fullfile(getenv('TSGCEWD_DATA'),'Chinese_Data'); % ALL 25 clean subjects
cfg.subjectFilePattern = 'S*_MI_left_right_clean.mat';
cfg.expectedSubjectCount = 25;
cfg.smokeFoldsPerWindow = 5;           % All five folds in each of five repeats
cfg.preprocessBandHz = [4 40];
cfg.removeEpochMean = true;
cfg.analysisWindowSec = [];
cfg.channelMode = 'motor20';
cfg.selectedChannels = {'FC5','FC3','FC1','FCz','FC2','FC4','FC6', ...
    'C5','C3','C1','Cz','C2','C4','C6', ...
    'CP5','CP3','CP1','CP2','CP4','CP6'};
cfg.windows = struct('id',{'W1','W2','W3','W4','W5'}, ...
    'label',{'0-4.0s','0-2.0s','0.5-2.5s','0.5-3.5s','1.0-3.5s'}, ...
    'start',{0,0,0.5,0.5,1.0},'end',{4.0,2.0,2.5,3.5,3.5});
cfg.numRepeats = 5;
cfg.numFoldsDefault = 5;
cfg.rngSeed = 42;
cfg.profileName = 'Loose';
cfg.K_signal_range = 2:10;
cfg.minSignalModes = 2;
cfg.maxSignalModes = 10;
cfg.currentKRangeName = 'Loose';
cfg.KRangeNames = {'Loose'};
cfg.KRangeList = {2:10};
cfg.evidenceBandHz = [4 40];
cfg.residualCutoffHz = 40;
cfg.transitionHz = 1.50;
cfg.alphaPower = 0.65;
cfg.betaCoherence = 2.50;
cfg.gammaStability = 1.50;
cfg.consensusFloor = 0.05;
cfg.consensusSmoothBins = 3;
cfg.peakMinDistanceHz = 1.50;
cfg.peakAbsThreshold = 0.03;
cfg.peakRelativeThreshold = 0.05;
cfg.peakLocalPromFrac = 0.010;
cfg.modelPenalty = 0.04;
cfg.persistenceScales = [1 2 3 4 5 6];
cfg.persistenceMatchHz = 2.00;
cfg.persistenceMin = 0.20;
cfg.peakQualityMinFrac = 0.05;
cfg.peakEnergyCoverage = 0.98;
cfg.mergeMinModeWidthHz = 1.50;
cfg.mergeWeakPeakRatio = 0.18;
cfg.mergeShallowValleyFrac = 0.04;
cfg.valleyGuardHz = 0.75;
cfg.valleyQuantile = 0.30;
cfg.centerBiasStrength = 1.20;
cfg.balancePenaltyStrength = 0.35;
cfg.lowValleyFallbackFrac = 0.35;
cfg.cspPairs = 2;
cfg.cspReg = 1e-3;
cfg.standardCSPBandHz = [8 30];
cfg.includeEntropyCoherence = false;
cfg.entropyBins = 16;
cfg.jifClipHz = [0 45];
cfg.useFeatureSelection = true;
cfg.maxSelectedFeatures = 50;
cfg.classifierName = 'Logistic';
cfg.featureSetName = 'D_ModeWiseCSP';
cfg.compareOptionalBaselines = false;
cfg.fbcspBandsHz = [4 8;8 12;12 16;16 20;20 24;24 28];
cfg.reconstructionNote = 'Independent source reconstruction; TRAIN-ONLY feature validity; not the lost original script';

if isempty(cfg.dataDir)
    here = fileparts(mfilename('fullpath'));
    if ~isempty(dir(fullfile(pwd,cfg.subjectFilePattern)))
        cfg.dataDir = pwd;
    elseif ~isempty(dir(fullfile(here,cfg.subjectFilePattern)))
        cfg.dataDir = here;
    else
        error(['Cannot locate subject files. Put the script in Chinese_MI_clean_subjects ' ...
            'or set cfg.dataDir to the folder containing S*_MI_left_right_clean.mat.']);
    end
end
if cfg.quickTest
    cfg.numRepeats = 1;
    suffix = 'results_S201_FIVE_WINDOWS_V3_SMOKETEST';
else
    suffix = ['results_CHINESE25_V3_' datestr(now,'yyyymmdd_HHMMSS')];
end
% V3 SAVE FIX: write outside OneDrive/Box, using a deliberately SHORT local path.
% Deep OneDrive path in first V2 run was 263 characters, greater than the
% traditional Windows MAX_PATH (260). HDF5-based -v7.3 MAT saves may fail.
% USERPROFILE normally expands to C:\Users\<yourusername>; MATLAB can write there.
localRoot = getenv('USERPROFILE');
if isempty(localRoot)
    localRoot = tempdir;  % fallback on non-Windows systems
end
cfg.outputDir = fullfile(localRoot,'TSGCEWD_RESULTS',suffix);
cfg.figureDir = fullfile(cfg.outputDir,'figures');
cfg.summaryCsv = fullfile(cfg.dataDir,'Chinese_MI_clean_summary.csv');
if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end
if ~exist(cfg.figureDir,'dir'), mkdir(cfg.figureDir); end
fprintf('\nV3 SAFE OUTPUT DIR: %s\n', cfg.outputDir);
if numel(fullfile(cfg.outputDir,'results_RECONSTRUCTED.mat')) >= 240
    warning('Output path is unusually long. Consider setting localRoot to a short local folder.');
end
subjectFiles = findChineseSubjectFiles(cfg);
if ~cfg.quickTest && numel(subjectFiles) ~= cfg.expectedSubjectCount
    error('Expected 25 clean files; found %d. Do not claim a 25-subject reproduction.',numel(subjectFiles));
end
if cfg.quickTest
    if isempty(subjectFiles), error('No subject files found.'); end
    subjectFiles = subjectFiles(1);
end
fprintf('\nCHINESE MI FIVE WINDOW RECONSTRUCTION (NOT ORIGINAL main_12)\n');
fprintf('Directory: %s\nFiles: %d | Windows: 5 | Repeats: %d\n',cfg.dataDir,numel(subjectFiles),cfg.numRepeats);
fprintf('Loose, D_ModeWiseCSP, Logistic | TRAIN-only features | window-first filtering | corrected peak alignment\n');

allRows = {}; boundaryRows = {}; failureRows = {}; subjectRows = {};
for si = 1:numel(subjectFiles)
    [~, base] = fileparts(subjectFiles{si});
    subjectID = regexprep(base,'_MI_left_right_clean$','');
    fprintf('\nSUBJECT %s (%d/%d)\n',subjectID,si,numel(subjectFiles));
    try
        D = loadChineseMISubject(subjectFiles{si}, cfg);
        % Source reconstruction was filtering the full 4 s before cropping.
        % For a time-limited window analysis we select channels/labels first,
        % crop ORIGINAL samples, then demean/filter INSIDE each window.
        % This avoids forward-backward filtering using information outside W2-W5.
        cfgLoad = cfg;
        cfgLoad.removeEpochMean = false;
        cfgLoad.preprocessBandHz = [];
        [Xfull,y,labels,note] = prepareChineseMIForAnalysis(D,cfgLoad);
        subjectRows(end+1,:) = {subjectID,D.filePath,D.fs,D.nTrialsRaw,D.nSamplesRaw,D.nChannelsRaw, ...
            size(Xfull,1),size(Xfull,2),size(Xfull,3),sum(y==1),sum(y==2),strjoin(labels,','),note}; %#ok<SAGROW>
        numFolds = chooseNumFolds(y,cfg.numFoldsDefault);
        for wi = 1:numel(cfg.windows)
            w = cfg.windows(wi);
            idx1 = round(w.start*D.fs)+1;
            idx2 = round(w.('end')*D.fs);  % half-open window [start,end), as in original log
            if idx1 < 1 || idx2 > size(Xfull,3) || idx1 >= idx2
                error('Window %s exceeds epoch extent for %s.',w.id,subjectID);
            end
            X = Xfull(:,:,idx1:idx2);
            if cfg.removeEpochMean
                X = X - mean(X,3);
            end
            if ~isempty(cfg.preprocessBandHz)
                X = bandpassEpochs(X,D.fs,cfg.preprocessBandHz);
            end
            fprintf('  %s %s: indices %d:%d (%d samples) | cropped BEFORE filtering\n',w.id,w.label,idx1,idx2,size(X,3));
            for rep = 1:cfg.numRepeats
                foldID = makeStratifiedFolds(y,numFolds,cfg.rngSeed + 1000*si + rep);
                for fold = 1:min(numFolds,cfg.smokeFoldsPerWindow)
                    trainMask = foldID~=fold; testMask = foldID==fold;
                    ytr = y(trainMask); yte = y(testMask);
                    Xtr = X(trainMask,:,:); Xte = X(testMask,:,:);
                    runTimer = tic;
                    try
                        model = learnTSGCEWDModel(Xtr,D.fs,cfg);
                        modesTr = applyTSGCEWDFilterBank(Xtr,D.fs,model.boundariesHz);
                        modesTe = applyTSGCEWDFilterBank(Xte,D.fs,model.boundariesHz);
                        [Ftr,Fte,~] = trainExtractModeCSP(modesTr,ytr,modesTe,model,cfg);
                        [yhat,score,nRaw,nSel,flag] = trainPredictLogisticTrainOnly(Ftr,ytr,Fte,cfg);
                        met = computeMetrics(yte,yhat,score);
                        allRows(end+1,:) = {w.id,w.label,w.start,w.('end'),subjectID,rep,fold, ...
                            'Loose',vectorToString(cfg.K_signal_range),'D_ModeWiseCSP','Logistic', ...
                            numel(y),sum(y==1),sum(y==2),numel(ytr),numel(yte),nRaw,nSel, ...
                            met.Accuracy,met.BalancedAccuracy,met.Kappa,met.AUC, ...
                            model.Ksignal,model.Ktotal,vectorToString(model.boundariesHz),toc(runTimer),flag}; %#ok<SAGROW>
                        boundaryRows(end+1,:) = {w.id,w.label,subjectID,rep,fold,model.Ksignal, ...
                            model.Ktotal,vectorToString(model.peakAnchorsHz), ...
                            vectorToString(model.boundariesHz),char(model.modeDiscovery), ...
                            char(model.boundarySource),model.fallbackUsed}; %#ok<SAGROW>
                    catch foldError
                        failureRows(end+1,:) = {w.id,w.label,w.start,w.('end'),subjectID,rep,fold, ...
                            'D_ModeWiseCSP','Logistic',foldError.message}; %#ok<SAGROW>
                        warning('Fold failed: %s %s repeat %d fold %d: %s', ...
                            subjectID,w.id,rep,fold,foldError.message);
                    end
                end
            end
        end
    catch subjectError
        failureRows(end+1,:) = {'ALL','ALL',NaN,NaN,subjectID,NaN,NaN, ...
            'SUBJECT_FAILED','ALL',subjectError.message}; %#ok<SAGROW>
        warning('Subject failed: %s: %s',subjectID,subjectError.message);
    end
end

foldVars = {'WindowID','Window','WindowStartSec','WindowEndSec','Subject','Repeat','Fold', ...
    'AutoKProfile','KRange','FeatureSet','Classifier','NTrials','NClass1Left','NClass2Right', ...
    'NTrain','NTest','NFeaturesRaw','NFeaturesSelected','Accuracy','BalancedAccuracy','Kappa', ...
    'AUC','Ksignal','Ktotal','BoundariesHz','FoldRuntimeSec','Note'};
boundaryVars = {'WindowID','Window','Subject','Repeat','Fold','Ksignal','Ktotal', ...
    'PeakAnchorsHz','BoundariesHz','ModeDiscovery','BoundarySource','FallbackUsed'};
failVars = {'WindowID','Window','WindowStartSec','WindowEndSec','Subject','Repeat', ...
    'Fold','FeatureSet','Classifier','Message'};
subjectVars = {'Subject','FilePath','Fs','RawTrials','RawSamples','RawChannels', ...
    'AnalysisTrials','AnalysisChannels','AnalysisSamples','Class1Left','Class2Right','SelectedChannels','Note'};
foldTable = makeCellTable(allRows,foldVars);
boundaryTable = makeCellTable(boundaryRows,boundaryVars);
failedTable = makeCellTable(failureRows,failVars);
subjectInfoTable = makeCellTable(subjectRows,subjectVars);
if isempty(foldTable), error('No successful folds. Inspect warnings.'); end

summaryRows = {}; subWinRows = {}; kRows = {};
for wi=1:numel(cfg.windows)
    w=cfg.windows(wi); mask=strcmp(foldTable.WindowID,w.id);
    sub=foldTable(mask,:);
    if isempty(sub), continue; end
    ks=sub.Ksignal;
    summaryRows(end+1,:) = {w.id,w.label,mean(sub.Accuracy,'omitnan'), ...
        mean(sub.BalancedAccuracy,'omitnan'),mean(sub.Kappa,'omitnan'), ...
        mean(sub.AUC,'omitnan'),mean(ks,'omitnan'),median(ks,'omitnan'), ...
        sum(strcmp(failedTable.WindowID,w.id))}; %#ok<SAGROW>
    counts=zeros(1,9);
    for k=2:10, counts(k-1)=sum(ks==k); end
    kRows(end+1,:) = [{w.id,w.label},num2cell(counts),{mean(ks,'omitnan')}]; %#ok<SAGROW>
    subjects=unique(sub.Subject,'stable');
    for sj=1:numel(subjects)
        id=subjects{sj}; z=sub(strcmp(sub.Subject,id),:);
        subWinRows(end+1,:)={id,w.id,w.label,mean(z.Accuracy,'omitnan'), ...
            mean(z.BalancedAccuracy,'omitnan'),mean(z.Kappa,'omitnan'), ...
            mean(z.AUC,'omitnan'),mean(z.Ksignal,'omitnan'),z.NTrials(1),height(z)}; %#ok<SAGROW>
    end
end
overallWindowSummary = makeCellTable(summaryRows, ...
    {'WindowID','Window','Accuracy','BalancedAccuracy','Kappa','AUC','MeanK','MedianK','FailureCount'});
kDistributionByWindow = makeCellTable(kRows, ...
    {'WindowID','Window','K2','K3','K4','K5','K6','K7','K8','K9','K10','MeanK'});
subjectWindowSummary=makeCellTable(subWinRows, ...
    {'Subject','WindowID','Window','Accuracy','BalancedAccuracy','Kappa','AUC','MeanK','NTrials','NFoldRuns'});
subjects=unique(subjectWindowSummary.Subject,'stable'); bestRows={};
for j=1:numel(subjects)
    r=subjectWindowSummary(strcmp(subjectWindowSummary.Subject,subjects{j}),:);
    [~,ix]=max(r.BalancedAccuracy);
    bestRows(end+1,:) = {subjects{j},r.WindowID{ix},r.Window{ix},r.Accuracy(ix), ...
        r.BalancedAccuracy(ix),r.Kappa(ix),r.AUC(ix),r.MeanK(ix),r.NTrials(ix)}; %#ok<SAGROW>
end
subjectBestWindow = makeCellTable(bestRows, ...
    {'Subject','BestWindowID','BestWindow','Accuracy','BalancedAccuracy','Kappa','AUC','MeanK','NTrials'});

% V3 RELIABILITY: save CSV records before MAT and XLSX. This means a problem
% with the MAT writer cannot erase the calculated fold results.
matFile=fullfile(cfg.outputDir,'results_RECONSTRUCTED.mat');
items={ ...
    'FoldResults',foldTable;'BoundaryRecords',boundaryTable;'Failures',failedTable; ...
    'SubjectInfo',subjectInfoTable;'OverallWindowSummary',overallWindowSummary; ...
    'SubjectWindowSummary',subjectWindowSummary;'SubjectBestWindow',subjectBestWindow; ...
    'KDistribution_by_Window',kDistributionByWindow};
fprintf('\nV3: Writing CSV evidence BEFORE MAT save ...\n');
for i=1:size(items,1)
    safeWriteCsv(items{i,2},fullfile(cfg.outputDir,[items{i,1} '.csv']));
end
% Small smoke-test tables do not require -v7.3. Use -v7 with atomic rename.
% Never modify or overwrite the historical Chinese five-window results.
tempMat=fullfile(cfg.outputDir,'results_RECONSTRUCTED_partial.mat');
try
    if exist(tempMat,'file')==2, delete(tempMat); end
    save(tempMat,'cfg','foldTable','boundaryTable','failedTable','subjectInfoTable', ...
        'overallWindowSummary','subjectWindowSummary','subjectBestWindow','kDistributionByWindow','-v7');
    if exist(matFile,'file')==2, delete(matFile); end
    [moveOK,moveMessage]=movefile(tempMat,matFile);
    if ~moveOK, error('Could not rename completed MAT file: %s',moveMessage); end
    fprintf('V3: MAT saved successfully: %s\n',matFile);
catch ME_save
    warning('V3 MAT save failed: %s',ME_save.message);
    warning('CSV results are preserved in %s. Do not delete that folder.',cfg.outputDir);
end
try
    xlsx=fullfile(cfg.outputDir,'results_RECONSTRUCTED.xlsx');
    for i=1:size(items,1)
        writetable(items{i,2},xlsx,'Sheet',items{i,1});
    end
catch ex
    warning('Workbook export failed; CSV and MAT are saved. Error: %s',ex.message);
end
try
    f=figure('Color','w');
    bar(100*overallWindowSummary.BalancedAccuracy);
    ylabel('Balanced accuracy (%)'); grid on;
    xticks(1:height(overallWindowSummary));
    xticklabels(overallWindowSummary.WindowID);
    title('Chinese MI five-window reconstruction (not original results)');
    saveas(f,fullfile(cfg.figureDir,'Fig_Reconstructed_BalancedAccuracy.png'));
    close(f);
catch ex
    warning('Optional figure failed: %s',ex.message);
end
fprintf('\nRECONSTRUCTION COMPLETE: %d successful fold records, %d failures.\n', ...
    height(foldTable),height(failedTable));
for i=1:height(overallWindowSummary)
    fprintf('%s | Balanced accuracy %.2f%% | mean K %.3f\n', ...
        overallWindowSummary.WindowID{i},100*overallWindowSummary.BalancedAccuracy(i), ...
        overallWindowSummary.MeanK(i));
end
fprintf('Saved to: %s\nCompare to ORIGINAL archived FoldResults.csv before any publication.\n',cfg.outputDir);
if height(foldTable)==3125 && height(failedTable)==0
    fprintf('\nFULL RUN PASSED: 3125/3125 folds and ZERO failures.\n');
else
    warning('INCOMPLETE RUN: %d of 3125 fold records, %d failures. Upload outputs for diagnosis; do not claim completed validation.', height(foldTable),height(failedTable));
end


%% Below: identical TS-GC-EWD/CSP/scoring helper bodies extracted from main_11.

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

function files = findChineseSubjectFiles(cfg)
    listing = dir(fullfile(cfg.dataDir, cfg.subjectFilePattern));
    names = {listing.name};
    [~, order] = sort(names);
    listing = listing(order);
    files = cell(1, numel(listing));
    for i = 1:numel(listing)
        files{i} = fullfile(listing(i).folder, listing(i).name);
    end
end

function D = loadChineseMISubject(filePath, cfg)
    S = load(filePath);
    required = {'X','y','fs','chanlabels'};
    for i = 1:numel(required)
        if ~isfield(S, required{i})
            error('Chinese clean MI file is missing required variable: %s', required{i});
        end
    end

    D = struct();
    D.filePath = filePath;
    D.fs = double(S.fs);
    if numel(D.fs) > 1, D.fs = D.fs(1); end
    D.y = double(S.y(:));
    D.clab = normalizeChannelLabels(S.chanlabels);

    Xraw = single(S.X);
    D.nTrialsRaw = numel(D.y);
    D.nChannelsRaw = numel(D.clab);
    sz = size(Xraw);

    if ndims(Xraw) ~= 3
        error('Expected X to be 3D, but size(X) = %s', mat2str(size(Xraw)));
    end

    % Convert to trials x channels x samples.
    if sz(1) == D.nTrialsRaw && sz(3) == D.nChannelsRaw
        X = permute(Xraw, [1 3 2]);       % trials x channels x samples
    elseif sz(1) == D.nTrialsRaw && sz(2) == D.nChannelsRaw
        X = Xraw;                         % already trials x channels x samples
    elseif sz(1) == D.nChannelsRaw && sz(3) == D.nTrialsRaw
        X = permute(Xraw, [3 1 2]);
    elseif sz(2) == D.nTrialsRaw && sz(1) == D.nChannelsRaw
        X = permute(Xraw, [2 1 3]);
    else
        error('Could not infer X dimension order. size(X)=%s, trials=%d, channels=%d', mat2str(sz), D.nTrialsRaw, D.nChannelsRaw);
    end

    D.X = double(X);
    D.nSamplesRaw = size(D.X,3);

    if isfield(S, 'times_sec')
        D.timesSec = double(S.times_sec(:));
    else
        D.timesSec = (0:D.nSamplesRaw-1)' ./ D.fs;
    end
    if numel(D.timesSec) ~= D.nSamplesRaw
        D.timesSec = (0:D.nSamplesRaw-1)' ./ D.fs;
    end

    if isfield(S, 'subject_id')
        try
            D.subjectID = char(S.subject_id(:)');
        catch
            [~, nm] = fileparts(filePath);
            D.subjectID = regexprep(nm, '_MI_left_right_clean$', '');
        end
    else
        [~, nm] = fileparts(filePath);
        D.subjectID = regexprep(nm, '_MI_left_right_clean$', '');
    end

    fprintf('Loaded %s\n', filePath);
    fprintf('Sampling rate: %.1f Hz | raw X after orientation: %d trials x %d channels x %d samples | labels=%d\n', ...
        D.fs, size(D.X,1), size(D.X,2), size(D.X,3), numel(D.y));
    fprintf('Class 1 left: %d | Class 2 right: %d\n', sum(D.y==1), sum(D.y==2));
end

function [X, y, selectedLabels, note] = prepareChineseMIForAnalysis(D, cfg)
    X = D.X;
    y = D.y;
    note = '';

    validMask = ~isnan(y) & ismember(y, [1 2]);
    X = X(validMask,:,:);
    y = y(validMask);

    if strcmpi(cfg.channelMode, 'all59')
        chanIdx = 1:numel(D.clab);
    else
        chanIdx = findSelectedChannels(D.clab, cfg.selectedChannels);
    end
    selectedLabels = D.clab(chanIdx);
    X = X(:, chanIdx, :);

    if ~isempty(cfg.analysisWindowSec)
        t = D.timesSec(:);
        keep = t >= cfg.analysisWindowSec(1) & t <= cfg.analysisWindowSec(2);
        if sum(keep) >= 10
            X = X(:,:,keep);
            note = sprintf('Cropped to %.3f-%.3f sec.', cfg.analysisWindowSec(1), cfg.analysisWindowSec(2));
        else
            note = 'Requested crop had too few samples; used full epoch.';
        end
    else
        note = 'Used full extracted clean MI epoch.';
    end

    if cfg.removeEpochMean
        X = X - mean(X, 3);
    end

    if ~isempty(cfg.preprocessBandHz)
        X = bandpassEpochs(X, D.fs, cfg.preprocessBandHz);
    end
end

function labels = normalizeChannelLabels(clab)
    if iscell(clab)
        labels = clab(:)';
    elseif isstring(clab)
        labels = cellstr(clab(:)');
    elseif ischar(clab)
        labels = cellstr(clab);
        labels = labels(:)';
    else
        error('Unsupported channel-label format.');
    end
    labels = cellfun(@(s) strtrim(char(s)), labels, 'UniformOutput', false);
end

function idx = findSelectedChannels(clab, wanted)
    idx = nan(1, numel(wanted));
    for i = 1:numel(wanted)
        hit = find(strcmpi(clab, wanted{i}), 1);
        if isempty(hit)
            error('Requested channel not found: %s', wanted{i});
        end
        idx(i) = hit;
    end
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

function K = chooseNumFolds(y, defaultK)
    classes = unique(y(:));
    minClass = inf;
    for i = 1:numel(classes)
        minClass = min(minClass, sum(y == classes(i)));
    end
    K = min(defaultK, minClass);
    K = max(2, K);
end

function foldID = makeStratifiedFolds(y, K, seed)
    rng(seed);
    y = y(:);
    foldID = zeros(size(y));
    classes = unique(y);
    for ci = 1:numel(classes)
        idx = find(y == classes(ci));
        idx = idx(randperm(numel(idx)));
        for ii = 1:numel(idx)
            foldID(idx(ii)) = mod(ii-1, K) + 1;
        end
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

function T = makeCellTable(rows, varNames)
    if isempty(rows)
        T = cell2table(cell(0, numel(varNames)), 'VariableNames', varNames);
    else
        T = cell2table(rows, 'VariableNames', varNames);
    end
end

function safeWriteCsv(T, csvFile)
    try
        writetable(T, csvFile);
    catch MEcsv
        warning('Could not write CSV file %s: %s', csvFile, MEcsv.message);
    end
end

%% main_06_TSGCEWD_CSP_FBCSP_IVa_repeatedCV_statistics.m
% Repeated leakage-safe validation for:
%   Bandpower-LDA
%   CSP-LDA
%   FBCSP-LDA
%   TS-GC-EWD-CSP-LDA
%
% Dataset:
%   BCI Competition III Data set IVa
%   Subjects: aa, al, av, aw, ay
%   Variables: cnt, mrk, nfo
%   cnt = 0.1*double(cnt)
%   mrk.y: 1 = right hand, 2 = foot, NaN = hidden official test labels
%
% Fixed epoch:
%   0.5 to 3.5 seconds after cue
%
% Repeated CV:
%   10 repeats x stratified 5-fold CV where possible
%
% Critical leakage rule:
%   Every training operation is inside the training fold:
%     TS-GC-EWD boundaries
%     CSP filters
%     z-score
%     Fisher feature selection
%     LDA classifier
%
% Do not claim hidden-test accuracy or clinical validation.

clear; close all; clc;

%% ============================================================
% USER SETTINGS
%% ============================================================

base.dataDir = pwd;

% Example:

base.outputDir = fullfile(pwd, 'results_IVa_repeatedCV_statistics');
base.figureDir = fullfile(base.outputDir, 'figures');

base.subjects = {'aa','al','av','aw','ay'};

base.epochSec = [0.5 3.5];

base.eegScale = 0.1;
base.preprocessingBandHz = [4 40];
base.removeEpochMean = true;

base.preferredChannels = { ...
    'FC5','FC3','FC1','FCz','FC2','FC4','FC6', ...
    'C5','C3','C1','Cz','C2','C4','C6', ...
    'CP5','CP3','CP1','CPz','CP2','CP4','CP6'};

% Strong validation settings
base.numRepeats = 10;
base.numFoldsDefault = 5;
base.rngSeed = 42;

% For quick debugging only:
base.quickRun = false;
if base.quickRun
    base.numRepeats = 2;
end

% Feature/classifier settings
base.maxSelectedFeatures = 30;
base.rldaLambda = 0.20;

% CSP settings
base.cspPairs = 3;
base.cspReg = 1e-3;
base.broadCSPBand = [8 30];

% Bandpower baseline bands
base.bandpowerBands = [
    8 12
    12 16
    16 24
    24 30
    8 30
];

% FBCSP bands
base.fbBands = [
    4 8
    8 12
    12 16
    16 20
    20 24
    24 28
    28 32
    32 36
    36 40
];

% TS-GC-EWD settings
base.analysisBandHz = [4 40];
base.numSignalBands = 4;
base.smoothBins = 7;
base.peakPromFrac = 0.03;
base.peakMinDistanceHz = 2.0;
base.valleyGuardHz = 0.5;
base.transitionHz = 1.25;

base.powerExp = 0.65;
base.coherenceExp = 2.50;
base.stabilityExp = 1.50;
base.consensusFloor = 0.05;

base.valleyQuantile = 0.30;
base.centerBiasStrength = 1.20;
base.balancePenaltyStrength = 0.35;
base.lowValleyFallbackFrac = 0.35;

% Statistics
base.bootstrapN = 2000;
base.tieTol = 1e-12;

if ~exist(base.outputDir, 'dir'), mkdir(base.outputDir); end
if ~exist(base.figureDir, 'dir'), mkdir(base.figureDir); end

fprintf('\n============================================================\n');
fprintf('REPEATED CV STATISTICAL VALIDATION: IVa\n');
fprintf('TS-GC-EWD-CSP vs CSP/FBCSP/Bandpower\n');
fprintf('============================================================\n');
fprintf('Epoch: %.1f to %.1f s after cue\n', base.epochSec(1), base.epochSec(2));
fprintf('Repeats: %d | Folds: up to %d\n', base.numRepeats, base.numFoldsDefault);
fprintf('All decomposition, CSP, z-score, feature selection, and LDA steps are fold-wise.\n');

%% ============================================================
% MAIN EXPERIMENT
%% ============================================================

methodNames = { ...
    'Bandpower-LDA', ...
    'CSP-LDA', ...
    'FBCSP-LDA', ...
    'TS-GC-EWD-CSP-LDA', ...
    'TS-GC-EWD adaptive-FBCSP-style'};

FoldRows = [];
SubjectRepeatRows = [];

% For aggregated confusion matrices
ConfStore = struct();

for s = 1:numel(base.subjects)

    subj = base.subjects{s};

    fprintf('\n============================================================\n');
    fprintf('Loading subject %s\n', subj);
    fprintf('============================================================\n');

    filePath = findSubjectFile(base.dataDir, subj);
    D = loadSubjectIVa(filePath, base);

    fprintf('Subject %s: fs = %.1f Hz, channels = %d, cues = %d\n', ...
        subj, D.fs, numel(D.clab), numel(D.yAll));
    fprintf('Labelled = %d | Hidden NaN = %d\n', sum(~isnan(D.yAll)), sum(isnan(D.yAll)));

    chanIdx = selectMotorChannels(D.clab, base.preferredChannels);
    fprintf('Selected motor channels = %d\n', numel(chanIdx));

    D.cnt = preprocessContinuous(D.cnt, D.fs, base.preprocessingBandHz);

    [Xall, yAll, ~] = extractEpochs(D.cnt, D.mrkPos, D.yAll, chanIdx, D.fs, base);

    labelledMask = ~isnan(yAll);
    Xlab = Xall(labelledMask,:,:);
    yLab = yAll(labelledMask);

    if numel(unique(yLab)) < 2
        warning('Subject %s has fewer than two labelled classes. Skipping.', subj);
        continue;
    end

    Kfold = chooseNumFolds(yLab, base.numFoldsDefault);

    % Initialise confusion matrices for this subject
    for mi = 1:numel(methodNames)
        key = methodKey(methodNames{mi});
        ConfStore.(subj).(key) = zeros(2,2);
    end

    for rep = 1:base.numRepeats

        fprintf('\nSubject %s | Repeat %d/%d\n', subj, rep, base.numRepeats);

        foldSeed = base.rngSeed + 1000*s + rep;
        foldID = stratifiedFolds(yLab, Kfold, foldSeed);

        pred = struct();
        for mi = 1:numel(methodNames)
            key = methodKey(methodNames{mi});
            pred.(key) = nan(size(yLab));
        end

        for f = 1:Kfold

            fprintf('Subject %s | Repeat %d | Fold %d/%d\n', subj, rep, f, Kfold);

            trainMask = foldID ~= f;
            testMask  = foldID == f;

            Xtr = Xlab(trainMask,:,:);
            ytr = yLab(trainMask);

            Xte = Xlab(testMask,:,:);
            yte = yLab(testMask);

            %% ------------------------------------------------------------
            % A. Bandpower-LDA
            %% ------------------------------------------------------------

            t0 = tic;

            [FtrBP, FteBP] = extractBandpowerTrainTest(Xtr, Xte, D.fs, base.bandpowerBands);

            [FtrBPZ, muBP, sigBP] = zscoreTrain(FtrBP);
            FteBPZ = zscoreApply(FteBP, muBP, sigBP);

            idxBP = selectFeaturesFisher(FtrBPZ, ytr, base.maxSelectedFeatures);

            clfBP = trainRLDA(FtrBPZ(:,idxBP), ytr, base.rldaLambda);
            yhatBP = predictRLDA(clfBP, FteBPZ(:,idxBP));

            runtimeBP = toc(t0);
            metBP = classificationMetrics(yte, yhatBP);

            pred.BandpowerLDA(testMask) = yhatBP;
            ConfStore.(subj).BandpowerLDA = updateConfusion(ConfStore.(subj).BandpowerLDA, yte, yhatBP);

            FoldRows = [FoldRows; makeFoldRow(subj, rep, f, 'Bandpower-LDA', ...
                sum(trainMask), sum(testMask), metBP, size(FtrBP,2), numel(idxBP), ...
                "", false, 0, runtimeBP)]; %#ok<AGROW>

            %% ------------------------------------------------------------
            % B. CSP-LDA
            %% ------------------------------------------------------------

            t0 = tic;

            XtrCSP = bandpassEpochs(Xtr, D.fs, base.broadCSPBand);
            XteCSP = bandpassEpochs(Xte, D.fs, base.broadCSPBand);

            cspModel = trainCSP(XtrCSP, ytr, base.cspPairs, base.cspReg);

            FtrCSP = extractCSPFeatures(XtrCSP, cspModel.W);
            FteCSP = extractCSPFeatures(XteCSP, cspModel.W);

            [FtrCSPZ, muCSP, sigCSP] = zscoreTrain(FtrCSP);
            FteCSPZ = zscoreApply(FteCSP, muCSP, sigCSP);

            clfCSP = trainRLDA(FtrCSPZ, ytr, base.rldaLambda);
            yhatCSP = predictRLDA(clfCSP, FteCSPZ);

            runtimeCSP = toc(t0);
            metCSP = classificationMetrics(yte, yhatCSP);

            pred.CSPLDA(testMask) = yhatCSP;
            ConfStore.(subj).CSPLDA = updateConfusion(ConfStore.(subj).CSPLDA, yte, yhatCSP);

            FoldRows = [FoldRows; makeFoldRow(subj, rep, f, 'CSP-LDA', ...
                sum(trainMask), sum(testMask), metCSP, size(FtrCSP,2), size(FtrCSP,2), ...
                "8-30 Hz", false, 0, runtimeCSP)]; %#ok<AGROW>

            %% ------------------------------------------------------------
            % C. FBCSP-LDA
            %% ------------------------------------------------------------

            t0 = tic;

            [FtrFB, FteFB] = extractFBCSPTrainTest(Xtr, Xte, ytr, D.fs, base.fbBands, base);

            [FtrFBZ, muFB, sigFB] = zscoreTrain(FtrFB);
            FteFBZ = zscoreApply(FteFB, muFB, sigFB);

            idxFB = selectFeaturesFisher(FtrFBZ, ytr, base.maxSelectedFeatures);

            clfFB = trainRLDA(FtrFBZ(:,idxFB), ytr, base.rldaLambda);
            yhatFB = predictRLDA(clfFB, FteFBZ(:,idxFB));

            runtimeFB = toc(t0);
            metFB = classificationMetrics(yte, yhatFB);

            pred.FBCSPLDA(testMask) = yhatFB;
            ConfStore.(subj).FBCSPLDA = updateConfusion(ConfStore.(subj).FBCSPLDA, yte, yhatFB);

            FoldRows = [FoldRows; makeFoldRow(subj, rep, f, 'FBCSP-LDA', ...
                sum(trainMask), sum(testMask), metFB, size(FtrFB,2), numel(idxFB), ...
                "9 fixed bands", false, 0, runtimeFB)]; %#ok<AGROW>

            %% ------------------------------------------------------------
            % D. TS-GC-EWD-CSP-LDA
            %% ------------------------------------------------------------

            t0 = tic;

            [FtrTS, FteTS, tsInfo] = extractTSGCEWDCSPTrainTest(Xtr, Xte, ytr, D.fs, base);

            [FtrTSZ, muTS, sigTS] = zscoreTrain(FtrTS);
            FteTSZ = zscoreApply(FteTS, muTS, sigTS);

            idxTS = selectFeaturesFisher(FtrTSZ, ytr, base.maxSelectedFeatures);

            clfTS = trainRLDA(FtrTSZ(:,idxTS), ytr, base.rldaLambda);
            yhatTS = predictRLDA(clfTS, FteTSZ(:,idxTS));

            runtimeTS = toc(t0);
            metTS = classificationMetrics(yte, yhatTS);

            pred.TSGCEWDCSP(testMask) = yhatTS;
            pred.TSGCEWDadaptiveFBCSPstyle(testMask) = yhatTS;

            ConfStore.(subj).TSGCEWDCSP = updateConfusion(ConfStore.(subj).TSGCEWDCSP, yte, yhatTS);
            ConfStore.(subj).TSGCEWDadaptiveFBCSPstyle = updateConfusion(ConfStore.(subj).TSGCEWDadaptiveFBCSPstyle, yte, yhatTS);

            FoldRows = [FoldRows; makeFoldRow(subj, rep, f, 'TS-GC-EWD-CSP-LDA', ...
                sum(trainMask), sum(testMask), metTS, size(FtrTS,2), numel(idxTS), ...
                string(tsInfo.boundaryText), tsInfo.fallbackUsed, tsInfo.numDetectedPeaks, runtimeTS)]; %#ok<AGROW>

            FoldRows = [FoldRows; makeFoldRow(subj, rep, f, 'TS-GC-EWD adaptive-FBCSP-style', ...
                sum(trainMask), sum(testMask), metTS, size(FtrTS,2), numel(idxTS), ...
                "Same numerical features as TS-GC-EWD-CSP; adaptive filter-bank interpretation", ...
                tsInfo.fallbackUsed, tsInfo.numDetectedPeaks, runtimeTS)]; %#ok<AGROW>
        end

        %% Subject-repeat metrics

        for mi = 1:numel(methodNames)
            mname = methodNames{mi};
            key = methodKey(mname);

            metRep = classificationMetrics(yLab, pred.(key));

            SubjectRepeatRows = [SubjectRepeatRows; makeSubjectRepeatRow(subj, rep, mname, ...
                numel(yLab), sum(isnan(yAll)), Kfold, metRep)]; %#ok<AGROW>
        end
    end

    % Save aggregated repeated-CV confusion plots for this subject
    for mi = 1:numel(methodNames)
        key = methodKey(methodNames{mi});
        plotConfusionFromMatrix(ConfStore.(subj).(key), subj, methodNames{mi}, base.figureDir);
    end
end

%% ============================================================
% BUILD TABLES
%% ============================================================

FoldResults = struct2table(FoldRows);
SubjectRepeatResults = struct2table(SubjectRepeatRows);

SubjectSummary = makeSubjectSummary(SubjectRepeatResults);
PipelineMeanSummary = makePipelineMeanSummary(SubjectSummary);

PairwiseStats = makePairwiseStats(SubjectRepeatResults, SubjectSummary, base);
WinLossTable = makeWinLossTable(SubjectRepeatResults, SubjectSummary, base);
FallbackSummary = makeFallbackSummary(FoldResults);

%% ============================================================
% DISPLAY RESULTS
%% ============================================================

fprintf('\n============================================================\n');
fprintf('SUBJECT SUMMARY: MEAN ACROSS REPEATS\n');
fprintf('============================================================\n');
disp(SubjectSummary);

fprintf('\n============================================================\n');
fprintf('PIPELINE MEAN SUMMARY\n');
fprintf('============================================================\n');
disp(PipelineMeanSummary);

fprintf('\n============================================================\n');
fprintf('PAIRWISE STATS: TS-GC-EWD-CSP AGAINST BASELINES\n');
fprintf('============================================================\n');
disp(PairwiseStats);

fprintf('\n============================================================\n');
fprintf('WIN / LOSS / TIE TABLE\n');
fprintf('============================================================\n');
disp(WinLossTable);

fprintf('\n============================================================\n');
fprintf('TS-GC-EWD FALLBACK SUMMARY\n');
fprintf('============================================================\n');
disp(FallbackSummary);

%% ============================================================
% SAVE OUTPUTS
%% ============================================================

save(fullfile(base.outputDir, 'IVa_repeatedCV_statistics_all_results.mat'), ...
    'FoldResults','SubjectRepeatResults','SubjectSummary','PipelineMeanSummary', ...
    'PairwiseStats','WinLossTable','FallbackSummary','base','ConfStore','-v7.3');

try
    xlsxFile = fullfile(base.outputDir, 'IVa_repeatedCV_statistics_all_results.xlsx');
    writetable(FoldResults, xlsxFile, 'Sheet', 'FoldResults');
    writetable(SubjectRepeatResults, xlsxFile, 'Sheet', 'SubjectRepeat');
    writetable(SubjectSummary, xlsxFile, 'Sheet', 'SubjectSummary');
    writetable(PipelineMeanSummary, xlsxFile, 'Sheet', 'PipelineMean');
    writetable(PairwiseStats, xlsxFile, 'Sheet', 'PairwiseStats');
    writetable(WinLossTable, xlsxFile, 'Sheet', 'WinLoss');
    writetable(FallbackSummary, xlsxFile, 'Sheet', 'Fallback');
catch ME
    warning('Excel export failed: %s', ME.message);
end

plotPipelineMeanWithError(PipelineMeanSummary, base.figureDir);
plotSubjectWiseAccuracy(SubjectSummary, base.figureDir);
plotPairwiseDifferences(SubjectRepeatResults, base.figureDir);
plotFallbackSummary(FallbackSummary, base.figureDir);

%% ============================================================
% STRICT INTERPRETATION
%% ============================================================

fprintf('\n============================================================\n');
fprintf('STRICT REVIEWER-STYLE INTERPRETATION\n');
fprintf('============================================================\n');

[bestAcc, bestIdx] = max(PipelineMeanSummary.MeanAccuracy);
fprintf('Highest repeated-CV mean accuracy: %s = %.4f\n', ...
    PipelineMeanSummary.Method(bestIdx), bestAcc);

printComparisonInterpretation(PairwiseStats, 'TS-GC-EWD-CSP-LDA minus CSP-LDA');
printComparisonInterpretation(PairwiseStats, 'TS-GC-EWD-CSP-LDA minus FBCSP-LDA');
printComparisonInterpretation(PairwiseStats, 'TS-GC-EWD-CSP-LDA minus Bandpower-LDA');

overallFallback = sum(FallbackSummary.FallbackCount) / max(sum(FallbackSummary.TotalTSGCEWDFolds),1);
fprintf('Overall TS-GC-EWD fallback-boundary rate: %.4f\n', overallFallback);

fprintf('\nScientific conclusion template:\n');
fprintf('1. TS-GC-EWD is a decomposition method, not a classifier.\n');
fprintf('2. JIA/JIF remain proposal-aligned time-varying amplitude/frequency descriptors.\n');
fprintf('3. The strongest EEG decoding stage currently uses CSP-based spatial features.\n');
fprintf('4. If TS-GC-EWD-CSP is not clearly above CSP/FBCSP with confidence intervals and paired tests, do not claim EEG superiority.\n');
fprintf('5. If improvement is subject-specific, report subject heterogeneity honestly.\n');
fprintf('6. Do not claim clinical validation or official hidden-test accuracy.\n');
fprintf('7. Do not overclaim.\n');

%% ============================================================
%% LOCAL FUNCTIONS
%% ============================================================

function filePath = findSubjectFile(dataDir, subj)

p1 = fullfile(dataDir, sprintf('data_set_IVa_%s.mat', subj));
if exist(p1, 'file')
    filePath = p1;
    return;
end

files = dir(fullfile(dataDir, sprintf('data_set_IVa_%s*.mat', subj)));

if isempty(files)
    error('Could not find file for subject %s in folder: %s', subj, dataDir);
end

filePath = fullfile(files(1).folder, files(1).name);

end

function D = loadSubjectIVa(filePath, params)

S = load(filePath);

if ~isfield(S,'cnt') || ~isfield(S,'mrk')
    error('File must contain cnt and mrk.');
end

if isfield(S,'nfo')
    nfo = S.nfo;
elseif isfield(S,'info')
    nfo = S.info;
else
    error('File must contain nfo or info.');
end

D.cnt = params.eegScale * double(S.cnt);
D.mrkPos = double(S.mrk.pos(:));
D.yAll = double(S.mrk.y(:));
D.fs = double(nfo.fs);
D.clab = normaliseChannelLabels(nfo.clab);

end

function clabOut = normaliseChannelLabels(clab)

if iscell(clab)
    clabOut = cell(size(clab));
    for i = 1:numel(clab)
        clabOut{i} = strtrim(char(clab{i}));
    end
    clabOut = clabOut(:).';
elseif isstring(clab)
    clabOut = cellstr(clab(:).');
elseif ischar(clab)
    clabOut = cellstr(clab);
    clabOut = clabOut(:).';
else
    error('Unsupported channel-label format.');
end

end

function chanIdx = selectMotorChannels(clab, preferred)

chanIdx = [];

for i = 1:numel(preferred)
    hit = find(strcmpi(clab, preferred{i}), 1);
    if ~isempty(hit)
        chanIdx(end+1) = hit; %#ok<AGROW>
    end
end

if isempty(chanIdx)
    warning('Preferred motor channels not found. Using all channels.');
    chanIdx = 1:numel(clab);
end

chanIdx = unique(chanIdx, 'stable');

end

function cntFilt = preprocessContinuous(cnt, fs, bandHz)

nyq = fs/2;

if bandHz(2) >= nyq
    bandHz(2) = nyq - 1;
end

[b,a] = butter(4, bandHz/nyq, 'bandpass');
cntFilt = filtfilt(b, a, cnt);

end

function [X, y, validMask] = extractEpochs(cnt, mrkPos, yAll, chanIdx, fs, params)

startOffset = round(params.epochSec(1)*fs);
endOffset = round(params.epochSec(2)*fs);

nTrials = numel(mrkPos);
nChan = numel(chanIdx);
nSamp = endOffset - startOffset + 1;

Xtemp = nan(nTrials, nChan, nSamp);
validMask = false(nTrials,1);

for i = 1:nTrials
    st = mrkPos(i) + startOffset;
    en = mrkPos(i) + endOffset;

    if st >= 1 && en <= size(cnt,1)
        ep = cnt(st:en, chanIdx).';

        if params.removeEpochMean
            ep = ep - mean(ep,2);
        end

        Xtemp(i,:,:) = ep;
        validMask(i) = true;
    end
end

X = Xtemp(validMask,:,:);
y = yAll(validMask);

end

function Xf = bandpassEpochs(X, fs, bandHz)

[R,C,N] = size(X);
nyq = fs/2;

if bandHz(1) <= 0
    bandHz(1) = 0.5;
end

if bandHz(2) >= nyq
    bandHz(2) = nyq - 1;
end

[b,a] = butter(4, bandHz/nyq, 'bandpass');
Xf = zeros(size(X));

for r = 1:R
    for c = 1:C
        sig = squeeze(X(r,c,:));
        Xf(r,c,:) = filtfilt(b, a, sig);
    end
end

end

function Kfold = chooseNumFolds(y, Kdefault)

classes = unique(y(~isnan(y)));
minCount = inf;

for i = 1:numel(classes)
    minCount = min(minCount, sum(y == classes(i)));
end

Kfold = min(Kdefault, minCount);
Kfold = max(Kfold, 2);

end

function foldID = stratifiedFolds(y, K, seed)

rng(seed);
foldID = zeros(size(y));
classes = unique(y);

for c = 1:numel(classes)
    idx = find(y == classes(c));
    idx = idx(randperm(numel(idx)));

    for i = 1:numel(idx)
        foldID(idx(i)) = mod(i-1, K) + 1;
    end
end

end

%% ============================================================
% BANDPOWER
%% ============================================================

function [Ftr, Fte] = extractBandpowerTrainTest(Xtr, Xte, fs, bands)

Ftr = [];
Fte = [];

for b = 1:size(bands,1)
    bandHz = bands(b,:);

    XtrB = bandpassEpochs(Xtr, fs, bandHz);
    XteB = bandpassEpochs(Xte, fs, bandHz);

    FtrB = extractChannelLogVar(XtrB);
    FteB = extractChannelLogVar(XteB);

    Ftr = [Ftr FtrB]; %#ok<AGROW>
    Fte = [Fte FteB]; %#ok<AGROW>
end

end

function F = extractChannelLogVar(X)

[R,C,~] = size(X);
F = zeros(R,C);

for r = 1:R
    for c = 1:C
        sig = squeeze(X(r,c,:));
        F(r,c) = log(var(sig) + eps);
    end
end

F(~isfinite(F)) = 0;

end

%% ============================================================
% CSP / FBCSP
%% ============================================================

function cspModel = trainCSP(X, y, mPairs, reg)

classes = unique(y(:)).';

if numel(classes) ~= 2
    error('CSP requires exactly two classes.');
end

X1 = X(y == classes(1),:,:);
X2 = X(y == classes(2),:,:);

C1 = meanNormCov(X1);
C2 = meanNormCov(X2);

C = size(C1,1);

C1 = regulariseCov(C1, reg);
C2 = regulariseCov(C2, reg);
Csum = regulariseCov(C1 + C2, reg);

[V,D] = eig(C1, Csum);
evals = real(diag(D));

[~,ord] = sort(evals, 'descend');
V = real(V(:,ord));
evals = evals(ord);

m = min(mPairs, floor(C/2));
sel = [1:m, C-m+1:C];

W = V(:,sel).';

cspModel.W = W;
cspModel.evals = evals;
cspModel.classes = classes;

end

function Cavg = meanNormCov(X)

[R,C,~] = size(X);
Cavg = zeros(C,C);

for r = 1:R
    Xr = squeeze(X(r,:,:));
    Xr = Xr - mean(Xr,2);
    Cr = Xr * Xr.';
    Cr = Cr ./ (trace(Cr) + eps);
    Cavg = Cavg + Cr;
end

Cavg = Cavg / max(R,1);
Cavg = (Cavg + Cavg.')/2;

end

function Creg = regulariseCov(C, reg)

n = size(C,1);
scale = trace(C) / max(n,1);

if scale <= 0 || ~isfinite(scale)
    scale = 1;
end

Creg = (1-reg)*C + reg*scale*eye(n);
Creg = (Creg + Creg.')/2;

end

function F = extractCSPFeatures(X, W)

[R,~,~] = size(X);
nFilt = size(W,1);
F = zeros(R,nFilt);

for r = 1:R
    Xr = squeeze(X(r,:,:));
    Z = W * Xr;
    v = var(Z,0,2);
    v = v ./ (sum(v) + eps);
    F(r,:) = log(v + eps).';
end

F(~isfinite(F)) = 0;

end

function [Ftr, Fte] = extractFBCSPTrainTest(Xtr, Xte, ytr, fs, bands, params)

Ftr = [];
Fte = [];

for b = 1:size(bands,1)
    bandHz = bands(b,:);

    XtrB = bandpassEpochs(Xtr, fs, bandHz);
    XteB = bandpassEpochs(Xte, fs, bandHz);

    cspModel = trainCSP(XtrB, ytr, params.cspPairs, params.cspReg);

    FtrB = extractCSPFeatures(XtrB, cspModel.W);
    FteB = extractCSPFeatures(XteB, cspModel.W);

    Ftr = [Ftr FtrB]; %#ok<AGROW>
    Fte = [Fte FteB]; %#ok<AGROW>
end

end

%% ============================================================
% TS-GC-EWD + CSP
%% ============================================================

function [Ftr, Fte, info] = extractTSGCEWDCSPTrainTest(Xtr, Xte, ytr, fs, params)

decModel = learnTSGCEWDModel(Xtr, fs, params);

Ytr = applyTSGCEWD(Xtr, decModel);
Yte = applyTSGCEWD(Xte, decModel);

K = size(Ytr,3);

Ftr = [];
Fte = [];

for k = 1:K
    XtrK = squeeze(Ytr(:,:,k,:));
    XteK = squeeze(Yte(:,:,k,:));

    if ndims(XtrK) == 2
        XtrK = reshape(XtrK, [1 size(XtrK,1) size(XtrK,2)]);
    end

    if ndims(XteK) == 2
        XteK = reshape(XteK, [1 size(XteK,1) size(XteK,2)]);
    end

    cspModel = trainCSP(XtrK, ytr, params.cspPairs, params.cspReg);

    FtrK = extractCSPFeatures(XtrK, cspModel.W);
    FteK = extractCSPFeatures(XteK, cspModel.W);

    Ftr = [Ftr FtrK]; %#ok<AGROW>
    Fte = [Fte FteK]; %#ok<AGROW>
end

info = struct();
info.boundaryText = sprintf('Boundaries %s | %d adaptive modes', ...
    mat2str(round(decModel.boundariesHz,2)), K);
info.fallbackUsed = decModel.fallbackUsed;
info.numDetectedPeaks = decModel.numDetectedPeaks;

end

function model = learnTSGCEWDModel(X, fs, params)

tic;

params.fs = fs;

[R,C,N] = size(X);
Xf = fft(X, [], 3);

idx = 1:(floor(N/2)+1);
freq = (idx-1)*fs/N;
F = numel(freq);

P = abs(Xf(:,:,idx)).^2;
Pn = P ./ (sum(P,3) + eps);

pbar = squeeze(mean(mean(Pn,1),2));
pbar = smoothVec(pbar(:).', params.smoothBins);

kappa = zeros(1,F);

for fi = 1:F
    A = squeeze(Xf(:,:,idx(fi)));
    S = (A.' * conj(A)) / R;
    Sh = (S + S')/2;
    ev = eig(Sh);
    kappa(fi) = max(real(ev)) / (real(trace(S)) + eps);
end

trialMean = squeeze(mean(Pn,2));
cvT = std(trialMean,0,1) ./ (mean(trialMean,1) + eps);
stab = smoothVec(1 ./ (1 + cvT), params.smoothBins);

pN = normCurve(pbar);
kN = normCurve(kappa);
sN = normCurve(stab);

Q = (pN.^params.powerExp) .* ...
    ((params.consensusFloor + kN).^params.coherenceExp) .* ...
    ((params.consensusFloor + sN).^params.stabilityExp);

Q = normCurve(smoothVec(Q, params.smoothBins));

[boundariesHz, fallbackUsed, numDetectedPeaks] = selectSVMB(freq, Q, pbar, kappa, stab, params, params.numSignalBands);

freqFull = (0:N-1)*fs/N;
freqFold = min(freqFull, fs - freqFull);

H = buildTightFilters(freqFold, boundariesHz, fs, params.transitionHz);

model.fs = fs;
model.N = N;
model.freq = freq;
model.Q = Q;
model.pbar = pbar;
model.kappa = kappa;
model.trialStability = stab;
model.boundariesHz = boundariesHz;
model.H = H;
model.fallbackUsed = fallbackUsed;
model.numDetectedPeaks = numDetectedPeaks;
model.runtimeSec = toc;

end

function Y = applyTSGCEWD(X, model)

[R,C,N] = size(X);
K = size(model.H,1);

Xf = fft(X, [], 3);
Y = zeros(R,C,K,N);

for k = 1:K
    Hk = reshape(model.H(k,:),1,1,N);
    Y(:,:,k,:) = real(ifft(Xf .* Hk, [], 3));
end

end

function [boundariesHz, fallbackUsed, numDetectedPeaks] = selectSVMB(freq, Q, pbar, kappa, stab, params, Ksig)

fallbackUsed = false;

fmin = params.analysisBandHz(1);
fmax = params.analysisBandHz(2);

if isfield(params,'fs') && ~isempty(params.fs)
    nyq = params.fs/2;
else
    nyq = max(freq);
end

idxBand = freq >= fmin & freq <= fmax;

f = freq(idxBand);
q = normCurve(smoothVec(Q(idxBand), params.smoothBins));
p = normCurve(smoothVec(pbar(idxBand), params.smoothBins));
c = normCurve(smoothVec(kappa(idxBand), params.smoothBins));
s = normCurve(smoothVec(stab(idxBand), params.smoothBins));

peaks = detectPeaks(f, q, Ksig, params);
numDetectedPeaks = numel(peaks);

if numDetectedPeaks < Ksig
    fallbackUsed = true;
    peaks = linspace(fmin+4, fmax-4, Ksig);
end

peaks = sort(peaks(:).');
interior = zeros(1, Ksig-1);

for i = 1:Ksig-1
    interior(i) = svmbBoundary(f, q, p, c, s, peaks(i), peaks(i+1), params);
end

boundariesHz = unique(sort([0 interior fmax nyq]));

end

function peaks = detectPeaks(f, q, Ksig, params)

q = normCurve(q);

ispk = false(size(q));
ispk(2:end-1) = q(2:end-1) > q(1:end-2) & q(2:end-1) >= q(3:end);

idx = find(ispk);
idx = idx(q(idx) >= params.peakPromFrac);

if isempty(idx)
    peaks = [];
    return;
end

peakFreq = f(idx);
peakAmp = q(idx);

[~,ord] = sort(peakAmp,'descend');
peakFreq = peakFreq(ord);

selected = [];

for i = 1:numel(peakFreq)
    if isempty(selected) || all(abs(peakFreq(i)-selected) >= params.peakMinDistanceHz)
        selected(end+1) = peakFreq(i); %#ok<AGROW>
    end

    if numel(selected) == Ksig
        break;
    end
end

peaks = sort(selected);

end

function bhz = svmbBoundary(f, curve, pbar, kappa, stab, lp, rp, params)

L = lp + params.valleyGuardHz;
R = rp - params.valleyGuardHz;

if R <= L
    bhz = (lp + rp)/2;
    return;
end

idx = f >= L & f <= R;

if ~any(idx)
    bhz = (lp + rp)/2;
    return;
end

ff = f(idx);

V = 0.55*normCurve(curve(idx)) + ...
    0.20*normCurve(pbar(idx)) + ...
    0.15*normCurve(kappa(idx)) + ...
    0.10*normCurve(stab(idx));

V = normCurve(V);

thr = min(V) + params.valleyQuantile*(max(V)-min(V)+eps);
low = V <= thr;

if ~any(low)
    [~,ord] = sort(V,'ascend');
    low = false(size(V));
    nKeep = max(3, round(params.lowValleyFallbackFrac*numel(ord)));
    low(ord(1:nKeep)) = true;
end

fLow = ff(low);
vLow = V(low);

mid = (lp + rp)/2;
span = max(rp-lp, eps);

mass = (max(vLow)-vLow+eps) .* ...
    exp(-params.centerBiasStrength*((fLow-mid)./(0.5*span)).^2) ./ ...
    (1 + params.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));

if sum(mass) <= eps
    bhz = median(fLow);
else
    bhz = sum(fLow.*mass) / sum(mass);
end

bhz = max(L, min(R, bhz));

end

function H = buildTightFilters(freqFold, b, fs, tau)

K = numel(b)-1;
N = numel(freqFold);
U = zeros(K,N);

for k = 1:K
    if k == 1
        L = ones(1,N);
    else
        L = smoothRise(freqFold, b(k), tau);
    end

    if k == K
        Rw = ones(1,N);
    else
        Rw = smoothFall(freqFold, b(k+1), tau);
    end

    U(k,:) = L .* Rw;
end

H = U ./ sqrt(sum(U.^2,1) + eps);
H(:, freqFold < 0 | freqFold > fs/2) = 0;

end

function y = smoothRise(f,c,tau)

y = zeros(size(f));
y(f >= c+tau) = 1;

idx = f > c-tau & f < c+tau;
u = (f(idx)-(c-tau))/(2*tau);
y(idx) = 0.5 - 0.5*cos(pi*u);

end

function y = smoothFall(f,c,tau)

y = ones(size(f));
y(f >= c+tau) = 0;

idx = f > c-tau & f < c+tau;
u = (f(idx)-(c-tau))/(2*tau);
y(idx) = 0.5 + 0.5*cos(pi*u);

end

%% ============================================================
% FEATURE SELECTION AND LDA
%% ============================================================

function idx = selectFeaturesFisher(F, y, maxFeatures)

classes = unique(y(:)).';

if numel(classes) ~= 2
    idx = 1:min(size(F,2), maxFeatures);
    return;
end

F1 = F(y == classes(1),:);
F2 = F(y == classes(2),:);

m1 = mean(F1,1);
m2 = mean(F2,1);

v1 = var(F1,0,1);
v2 = var(F2,0,1);

score = (m1 - m2).^2 ./ (v1 + v2 + eps);
score(~isfinite(score)) = 0;

[~,ord] = sort(score,'descend');

nKeep = min(maxFeatures, size(F,2));
idx = ord(1:nKeep);
idx = sort(idx);

end

function [Z, mu, sig] = zscoreTrain(F)

mu = mean(F,1);
sig = std(F,0,1);

sig(sig < 1e-8 | ~isfinite(sig)) = 1;

Z = (F - mu) ./ sig;
Z(~isfinite(Z)) = 0;

end

function Z = zscoreApply(F, mu, sig)

Z = (F - mu) ./ sig;
Z(~isfinite(Z)) = 0;

end

function model = trainRLDA(F, y, lambda)

classes = unique(y(:)).';

if numel(classes) ~= 2
    error('RLDA expects exactly two classes.');
end

F1 = F(y == classes(1),:);
F2 = F(y == classes(2),:);

mu1 = mean(F1,1);
mu2 = mean(F2,1);

S1 = covSafe(F1);
S2 = covSafe(F2);

n1 = size(F1,1);
n2 = size(F2,1);

Sp = ((n1-1)*S1 + (n2-1)*S2) / max(n1+n2-2,1);

Sp = (1-lambda)*Sp + lambda*diag(diag(Sp));
Sp = Sp + 1e-5*eye(size(Sp));

model.classes = classes;
model.mu = [mu1; mu2];
model.invS = pinv(Sp);
model.logPrior = log([n1 n2] / (n1+n2));

end

function S = covSafe(F)

if size(F,1) <= 1
    S = eye(size(F,2));
    return;
end

S = cov(F);

if any(~isfinite(S(:)))
    S = eye(size(F,2));
end

end

function yhat = predictRLDA(model, F)

n = size(F,1);
scores = zeros(n,2);

for c = 1:2
    d = F - model.mu(c,:);
    scores(:,c) = -0.5*sum((d*model.invS).*d,2) + model.logPrior(c);
end

[~,idx] = max(scores,[],2);
yhat = model.classes(idx).';

end

%% ============================================================
% METRICS AND ROWS
%% ============================================================

function met = classificationMetrics(ytrue, ypred)

ytrue = ytrue(:);
ypred = ypred(:);

good = ~isnan(ytrue) & ~isnan(ypred);
ytrue = ytrue(good);
ypred = ypred(good);

if isempty(ytrue)
    met.acc = NaN;
    met.bacc = NaN;
    met.sens1 = NaN;
    met.sens2 = NaN;
    return;
end

met.acc = mean(ytrue == ypred);

if any(ytrue == 1)
    met.sens1 = mean(ypred(ytrue == 1) == 1);
else
    met.sens1 = NaN;
end

if any(ytrue == 2)
    met.sens2 = mean(ypred(ytrue == 2) == 2);
else
    met.sens2 = NaN;
end

met.bacc = meanIgnoreNaN([met.sens1 met.sens2]);

end

function row = makeFoldRow(subj, rep, fold, method, nTrain, nTest, met, nRaw, nSel, boundaries, fallbackUsed, nPeaks, runtime)

row = struct();
row.Subject = string(subj);
row.Repeat = rep;
row.Fold = fold;
row.Method = string(method);
row.Ntrain = nTrain;
row.Ntest = nTest;
row.Accuracy = met.acc;
row.BalancedAccuracy = met.bacc;
row.SensitivityClass1 = met.sens1;
row.SensitivityClass2 = met.sens2;
row.NumRawFeatures = nRaw;
row.NumSelectedFeatures = nSel;
row.Boundaries = string(boundaries);
row.FallbackUsed = logical(fallbackUsed);
row.NumDetectedPeaks = nPeaks;
row.Runtime_sec = runtime;

end

function row = makeSubjectRepeatRow(subj, rep, method, nLabelled, nHidden, kfold, met)

row = struct();
row.Subject = string(subj);
row.Repeat = rep;
row.Method = string(method);
row.Nlabelled = nLabelled;
row.Nhidden = nHidden;
row.Kfold = kfold;
row.Accuracy = met.acc;
row.BalancedAccuracy = met.bacc;
row.SensitivityClass1 = met.sens1;
row.SensitivityClass2 = met.sens2;

end

function C = updateConfusion(C, ytrue, ypred)

for i = 1:numel(ytrue)
    if ~isnan(ytrue(i)) && ~isnan(ypred(i))
        C(ytrue(i), ypred(i)) = C(ytrue(i), ypred(i)) + 1;
    end
end

end

%% ============================================================
% SUMMARY TABLES
%% ============================================================

function SubjectSummary = makeSubjectSummary(T)

subjects = unique(T.Subject, 'stable');
methods = unique(T.Method, 'stable');

rows = [];

for s = 1:numel(subjects)
    for m = 1:numel(methods)

        idx = T.Subject == subjects(s) & T.Method == methods(m);

        if ~any(idx)
            continue;
        end

        row = struct();
        row.Subject = subjects(s);
        row.Method = methods(m);
        row.MeanAccuracy = meanIgnoreNaN(T.Accuracy(idx));
        row.StdAccuracy = stdIgnoreNaN(T.Accuracy(idx));
        row.MeanBalancedAccuracy = meanIgnoreNaN(T.BalancedAccuracy(idx));
        row.StdBalancedAccuracy = stdIgnoreNaN(T.BalancedAccuracy(idx));
        row.NumRepeats = sum(idx);

        rows = [rows; row]; %#ok<AGROW>
    end
end

SubjectSummary = struct2table(rows);

end

function PipelineMeanSummary = makePipelineMeanSummary(SubjectSummary)

methods = unique(SubjectSummary.Method, 'stable');
rows = [];

for m = 1:numel(methods)

    idx = SubjectSummary.Method == methods(m);

    row = struct();
    row.Method = methods(m);
    row.MeanAccuracy = meanIgnoreNaN(SubjectSummary.MeanAccuracy(idx));
    row.StdAcrossSubjects = stdIgnoreNaN(SubjectSummary.MeanAccuracy(idx));
    row.MeanBalancedAccuracy = meanIgnoreNaN(SubjectSummary.MeanBalancedAccuracy(idx));
    row.StdBalancedAccuracy = stdIgnoreNaN(SubjectSummary.MeanBalancedAccuracy(idx));
    row.NumSubjects = sum(idx);
    row.Source = "Repeated CV new run";

    rows = [rows; row]; %#ok<AGROW>
end

PipelineMeanSummary = struct2table(rows);
[~,ord] = sort(PipelineMeanSummary.MeanAccuracy, 'descend');
PipelineMeanSummary = PipelineMeanSummary(ord,:);

end

function PairwiseStats = makePairwiseStats(SubjectRepeatResults, SubjectSummary, params)

comparisons = { ...
    'TS-GC-EWD-CSP-LDA','CSP-LDA'; ...
    'TS-GC-EWD-CSP-LDA','FBCSP-LDA'; ...
    'TS-GC-EWD-CSP-LDA','Bandpower-LDA'};

rows = [];

for c = 1:size(comparisons,1)

    A = comparisons{c,1};
    B = comparisons{c,2};

    dSubj = pairedDiffSubjectLevel(SubjectSummary, A, B);
    rows = [rows; makePairStatsRow(sprintf('%s minus %s', A, B), "subject", dSubj, params)]; %#ok<AGROW>

    dRep = pairedDiffSubjectRepeatLevel(SubjectRepeatResults, A, B);
    rows = [rows; makePairStatsRow(sprintf('%s minus %s', A, B), "subject-repeat", dRep, params)]; %#ok<AGROW>
end

PairwiseStats = struct2table(rows);

end

function d = pairedDiffSubjectLevel(T, A, B)

subjects = unique(T.Subject, 'stable');
d = [];

for s = 1:numel(subjects)
    idxA = T.Subject == subjects(s) & T.Method == string(A);
    idxB = T.Subject == subjects(s) & T.Method == string(B);

    if any(idxA) && any(idxB)
        d(end+1,1) = T.MeanAccuracy(idxA) - T.MeanAccuracy(idxB); %#ok<AGROW>
    end
end

end

function d = pairedDiffSubjectRepeatLevel(T, A, B)

subjects = unique(T.Subject, 'stable');
d = [];

for s = 1:numel(subjects)
    reps = unique(T.Repeat(T.Subject == subjects(s)), 'stable');

    for r = 1:numel(reps)
        idxA = T.Subject == subjects(s) & T.Repeat == reps(r) & T.Method == string(A);
        idxB = T.Subject == subjects(s) & T.Repeat == reps(r) & T.Method == string(B);

        if any(idxA) && any(idxB)
            d(end+1,1) = T.Accuracy(idxA) - T.Accuracy(idxB); %#ok<AGROW>
        end
    end
end

end

function row = makePairStatsRow(comparison, level, d, params)

d = d(~isnan(d));
n = numel(d);

row = struct();
row.Comparison = string(comparison);
row.Level = string(level);
row.Npairs = n;

if n == 0
    row.MeanDifference = NaN;
    row.MedianDifference = NaN;
    row.StdDifference = NaN;
    row.CohenDz = NaN;
    row.SignTestP = NaN;
    row.WilcoxonP = NaN;
    row.BootstrapCI_Low = NaN;
    row.BootstrapCI_High = NaN;
    row.Interpretation = "No paired data.";
    return;
end

row.MeanDifference = mean(d);
row.MedianDifference = median(d);
row.StdDifference = stdIgnoreNaN(d);

if row.StdDifference <= 1e-12 || isnan(row.StdDifference)
    row.CohenDz = NaN;
else
    row.CohenDz = row.MeanDifference / row.StdDifference;
end

row.SignTestP = signTestP(d);
row.WilcoxonP = wilcoxonP(d);

[lo, hi] = bootstrapCI(d, params.bootstrapN, params.rngSeed + 999);
row.BootstrapCI_Low = lo;
row.BootstrapCI_High = hi;

if row.BootstrapCI_Low > 0
    row.Interpretation = "TS-GC-EWD-CSP higher; CI above zero.";
elseif row.BootstrapCI_High < 0
    row.Interpretation = "TS-GC-EWD-CSP lower; CI below zero.";
else
    row.Interpretation = "Difference uncertain; CI crosses zero.";
end

end

function WinLossTable = makeWinLossTable(SubjectRepeatResults, SubjectSummary, params)

comparisons = { ...
    'TS-GC-EWD-CSP-LDA','CSP-LDA'; ...
    'TS-GC-EWD-CSP-LDA','FBCSP-LDA'; ...
    'TS-GC-EWD-CSP-LDA','Bandpower-LDA'};

rows = [];

for c = 1:size(comparisons,1)
    A = comparisons{c,1};
    B = comparisons{c,2};

    dSubj = pairedDiffSubjectLevel(SubjectSummary, A, B);
    rows = [rows; makeWinLossRow(sprintf('%s minus %s', A, B), "subject", dSubj, params.tieTol)]; %#ok<AGROW>

    dRep = pairedDiffSubjectRepeatLevel(SubjectRepeatResults, A, B);
    rows = [rows; makeWinLossRow(sprintf('%s minus %s', A, B), "subject-repeat", dRep, params.tieTol)]; %#ok<AGROW>
end

WinLossTable = struct2table(rows);

end

function row = makeWinLossRow(comparison, level, d, tol)

d = d(~isnan(d));

row = struct();
row.Comparison = string(comparison);
row.Level = string(level);
row.Wins = sum(d > tol);
row.Losses = sum(d < -tol);
row.Ties = sum(abs(d) <= tol);
row.N = numel(d);

end

function FallbackSummary = makeFallbackSummary(FoldResults)

subjects = unique(FoldResults.Subject, 'stable');
rows = [];

for s = 1:numel(subjects)

    idx = FoldResults.Subject == subjects(s) & FoldResults.Method == "TS-GC-EWD-CSP-LDA";

    row = struct();
    row.Subject = subjects(s);
    row.TotalTSGCEWDFolds = sum(idx);
    row.FallbackCount = sum(FoldResults.FallbackUsed(idx));
    row.FallbackRate = row.FallbackCount / max(row.TotalTSGCEWDFolds,1);

    rows = [rows; row]; %#ok<AGROW>
end

FallbackSummary = struct2table(rows);

end

%% ============================================================
% STATS HELPERS
%% ============================================================

function p = signTestP(d)

d = d(~isnan(d));
d = d(abs(d) > 1e-12);

n = numel(d);
if n == 0
    p = NaN;
    return;
end

w = sum(d > 0);
l = sum(d < 0);
k = min(w,l);

logTerms = zeros(k+1,1);

for i = 0:k
    logTerms(i+1) = gammaln(n+1) - gammaln(i+1) - gammaln(n-i+1) - n*log(2);
end

pOneSide = sum(exp(logTerms));
p = min(1, 2*pOneSide);

end

function p = wilcoxonP(d)

d = d(~isnan(d));
d = d(abs(d) > 1e-12);

if isempty(d)
    p = NaN;
    return;
end

if exist('signrank','file') == 2
    try
        p = signrank(d);
    catch
        p = NaN;
    end
else
    p = NaN;
end

end

function [lo, hi] = bootstrapCI(d, B, seed)

d = d(~isnan(d));
n = numel(d);

if n == 0
    lo = NaN;
    hi = NaN;
    return;
end

rng(seed);
bootMeans = zeros(B,1);

for b = 1:B
    idx = randi(n, [n 1]);
    bootMeans(b) = mean(d(idx));
end

bootMeans = sort(bootMeans);
loIdx = max(1, round(0.025*B));
hiIdx = min(B, round(0.975*B));

lo = bootMeans(loIdx);
hi = bootMeans(hiIdx);

end

%% ============================================================
% PLOTS
%% ============================================================

function plotPipelineMeanWithError(T, figureDir)

figure('Visible','off');

x = 1:height(T);
bar(x, T.MeanAccuracy); hold on;
errorbar(x, T.MeanAccuracy, T.StdAcrossSubjects, 'k.', 'LineWidth', 1.2);

set(gca,'XTick',x,'XTickLabel',cellstr(T.Method));
xtickangle(35);
ylabel('Mean repeated-CV accuracy');
title('Pipeline mean accuracy with across-subject SD', 'Interpreter','none');
grid on;

saveas(gcf, fullfile(figureDir, 'PipelineMeanAccuracy_RepeatedCV.png'));
close;

end

function plotSubjectWiseAccuracy(T, figureDir)

methods = unique(T.Method, 'stable');
subjects = unique(T.Subject, 'stable');

figure('Visible','off');
hold on;

for m = 1:numel(methods)
    y = nan(numel(subjects),1);

    for s = 1:numel(subjects)
        idx = T.Subject == subjects(s) & T.Method == methods(m);
        if any(idx)
            y(s) = T.MeanAccuracy(idx);
        end
    end

    plot(1:numel(subjects), y, '-o', 'LineWidth', 1.2);
end

set(gca,'XTick',1:numel(subjects),'XTickLabel',cellstr(subjects));
xlabel('Subject');
ylabel('Mean accuracy across repeats');
title('Subject-wise repeated-CV accuracy', 'Interpreter','none');
legend(cellstr(methods), 'Interpreter','none', 'Location','best');
grid on;

saveas(gcf, fullfile(figureDir, 'SubjectWiseAccuracy_RepeatedCV.png'));
close;

end

function plotPairwiseDifferences(T, figureDir)

comparisons = { ...
    'CSP-LDA', 'TS-GC-EWD-CSP minus CSP'; ...
    'FBCSP-LDA', 'TS-GC-EWD-CSP minus FBCSP'};

for c = 1:size(comparisons,1)

    baseline = comparisons{c,1};
    titleText = comparisons{c,2};

    d = pairedDiffSubjectRepeatLevel(T, 'TS-GC-EWD-CSP-LDA', baseline);

    figure('Visible','off');
    plot(d, 'o-', 'LineWidth', 1.2); hold on;
    yline(0,'--');
    xlabel('Subject-repeat pair');
    ylabel('Accuracy difference');
    title(titleText, 'Interpreter','none');
    grid on;

    fname = sprintf('PairwiseDifference_%s.png', safeName(titleText));
    saveas(gcf, fullfile(figureDir, fname));
    close;
end

end

function plotFallbackSummary(T, figureDir)

figure('Visible','off');
bar(categorical(T.Subject), T.FallbackRate);
ylabel('Fallback rate');
xlabel('Subject');
title('TS-GC-EWD fallback-boundary rate');
grid on;

saveas(gcf, fullfile(figureDir, 'TSGCEWD_FallbackRate.png'));
close;

end

function plotConfusionFromMatrix(C, subj, methodName, figureDir)

figure('Visible','off');
imagesc(C);
colorbar;
axis square;
xticks(1:2);
yticks(1:2);
xlabel('Predicted');
ylabel('True');
title(sprintf('%s | %s | repeated-CV confusion', subj, methodName), 'Interpreter','none');

for r = 1:2
    for c = 1:2
        text(c,r,num2str(C(r,c)), ...
            'HorizontalAlignment','center', ...
            'Color','w', ...
            'FontWeight','bold');
    end
end

fname = sprintf('Confusion_%s_%s.png', subj, safeName(methodName));
saveas(gcf, fullfile(figureDir, fname));
close;

end

%% ============================================================
% SMALL UTILITIES
%% ============================================================

function key = methodKey(methodName)

key = char(methodName);
key = strrep(key, '-', '');
key = strrep(key, ' ', '');
key = strrep(key, '+', '');
key = strrep(key, '/', '');
key = strrep(key, '\', '');
key = strrep(key, ':', '');

% Clean specific names
key = strrep(key, 'TSGCEWDCSPStyle', 'TSGCEWDadaptiveFBCSPstyle');

if strcmp(key, 'BandpowerLDA')
    return;
elseif strcmp(key, 'CSPLDA')
    return;
elseif strcmp(key, 'FBCSPLDA')
    return;
elseif strcmp(key, 'TSGCEWDCSP LDA')
    key = 'TSGCEWDCSP';
elseif strcmp(key, 'TSGCEWDCSP LDA')
    key = 'TSGCEWDCSP';
end

if strcmp(char(methodName), 'TS-GC-EWD-CSP-LDA')
    key = 'TSGCEWDCSP';
elseif strcmp(char(methodName), 'TS-GC-EWD adaptive-FBCSP-style')
    key = 'TSGCEWDadaptiveFBCSPstyle';
end

end

function s = safeName(x)

s = char(x);
s = strrep(s, ' ', '_');
s = strrep(s, '+', 'plus');
s = strrep(s, '-', '_');
s = strrep(s, '/', '_');
s = strrep(s, '\', '_');
s = strrep(s, ':', '_');

end

function y = smoothVec(x, win)

x = x(:).';

if win <= 1
    y = x;
else
    y = conv(x, ones(1,win)/win, 'same');
end

end

function y = normCurve(x)

x = x(:).';
x = x - min(x);
mx = max(x);

if mx <= eps
    y = zeros(size(x));
else
    y = x / mx;
end

end

function m = meanIgnoreNaN(x)

x = x(~isnan(x));

if isempty(x)
    m = NaN;
else
    m = mean(x);
end

end

function s = stdIgnoreNaN(x)

x = x(~isnan(x));

if numel(x) <= 1
    s = NaN;
else
    s = std(x);
end

end

function printComparisonInterpretation(PairwiseStats, comparisonName)

idx = PairwiseStats.Comparison == string(comparisonName) & PairwiseStats.Level == "subject";

if ~any(idx)
    fprintf('Comparison not found: %s\n', comparisonName);
    return;
end

fprintf('\n%s\n', comparisonName);
fprintf('Subject-level mean difference = %.4f\n', PairwiseStats.MeanDifference(idx));
fprintf('95%% bootstrap CI = [%.4f, %.4f]\n', ...
    PairwiseStats.BootstrapCI_Low(idx), PairwiseStats.BootstrapCI_High(idx));
fprintf('Sign-test p = %.4f | Wilcoxon p = %.4f\n', ...
    PairwiseStats.SignTestP(idx), PairwiseStats.WilcoxonP(idx));
fprintf('Interpretation: %s\n', PairwiseStats.Interpretation(idx));

end
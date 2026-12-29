%% main_03_TSGCEWD_MEMD_MVMD_Kcount_fixed.m
% -------------------------------------------------------------------------
% FULL FAIR SYNTHETIC COMPARISON:
% TS-GC-EWD versus MEWT-like, real MEMD, real MVMD-autoK, real MVMD-oracleK
% -------------------------------------------------------------------------
%
% PURPOSE
%   Corrected end-to-end version of the previous comparison script.
%
% MAJOR FIX 1: K-counting correction
%   For EWT-style methods:
%       signal K = number of detected signal peak anchors
%       total filters = signal filters + residual/high-frequency filter
%
%   The residual band [residualCutoffHz, fs/2] is NOT counted as a signal
%   mode and is NOT used for K accuracy, IF error, mode mixing, leakage, or
%   mode recovery metrics.
%
% MAJOR FIX 2: figure saving correction
%   The previous script used savefig, which can cause MATLAB Online/Web
%   graphics timeout. This version saves PNG/PDF automatically and makes
%   .fig saving optional/off by default.
%
% SCIENTIFIC SCOPE
%   Synthetic multichannel AM-FM decomposition validation only.
%   No real EEG classification.
%   No clinical claim.
%   No hidden-test claim.
%   No artifact-removal claim.
%   No automatic claim of superiority over MEMD/MVMD unless tables support it.
%
% REQUIRED EXTERNAL ZIPS IN CURRENT FOLDER
%   MVMD_ver1.m.zip
%   MEMD_Supplement.zip
%
% -------------------------------------------------------------------------

clear; clc; close all;
format compact;

fprintf('\n============================================================\n');
fprintf('FULL FAIR SYNTHETIC COMPARISON - K COUNT FIXED\n');
fprintf('TS-GC-EWD versus MEWT-like, real MEMD, real MVMD\n');
fprintf('============================================================\n');
fprintf('Synthetic decomposition validation only.\n');
fprintf('No real EEG classification, no clinical claim.\n');
fprintf('Signal K excludes EWT residual band.\n\n');

%% ------------------------------------------------------------------------
% User parameters
% -------------------------------------------------------------------------

params = struct();

% Main data parameters
params.fs = 250;
params.durationSec = 10;
params.numTrials = 40;
params.numChannels = 8;

% Runtime control
params.numSeeds = 10;
params.debugSmallRun = false;

if params.debugSmallRun
    params.numSeeds = 2;
end

% Frequency range
params.analysisBandHz = [4 45];
params.residualCutoffHz = 45;

% CS-PMD mode discovery
params.minSignalK = 2;
params.maxSignalK = 6;
params.preferredMaxSignalK = 4;
params.minPeakDistanceHz = 5.0;
params.candidateMergeHz = 2.0;
params.shallowSplitRatio = 0.23;
params.weakPeakQualityFrac = 0.24;
params.minPeakQualityAbs = 0.06;
params.edgeRejectHz = 1.0;
params.persistenceScalesHz = [0.35 0.55 0.85 1.20 1.70 2.30];

% Non-oracle rescue for missed broad modes
params.enableCoverageRescue = true;
params.rescueLargeGapHz = 11.0;
params.rescueMinSupportFrac = 0.20;

% TS-GC-EWD consensus curve
params.powerExp = 0.65;
params.coherenceExp = 2.50;
params.stabilityExp = 1.50;
params.consensusFloor = 0.05;

% SVMB boundary selection
params.valleyGuardHz = 0.80;
params.valleyQuantile = 0.35;
params.centerBiasStrength = 0.50;
params.balancePenaltyStrength = 0.10;
params.lowValleyFallbackFrac = 0.08;

% MVMD settings
params.mvmdAlpha = 2000;
params.mvmdTau = 0;
params.mvmdDC = 0;
params.mvmdInit = 1;
params.mvmdTol = 1e-7;
params.mvmdKsweep = 2:6;

% MEMD settings
params.memdDirections = max(64,2*params.numChannels);
params.memdStopCriterion = 'stop';

% Output settings
params.saveOutputs = true;
params.saveFigures = true;

params.outRoot = fullfile(pwd,'results_Kcount_fixed');
params.figRoot = fullfile(params.outRoot,'figures');

% IMPORTANT:
% savefig can timeout in MATLAB Online/Web graphics.
% PNG/PDF are saved by default.
% .fig is optional and OFF by default.
params.saveEditableFig = false;
params.closeFiguresAfterSaving = true;
params.figureVisible = 'off';      % use 'on' only for manual inspection

if params.saveOutputs
    if ~exist(params.outRoot,'dir'); mkdir(params.outRoot); end
    if ~exist(params.figRoot,'dir'); mkdir(params.figRoot); end

    diaryFile = fullfile(params.outRoot,'command_window_summary.txt');
    if exist(diaryFile,'file'); delete(diaryFile); end
    diary(diaryFile);
end

fprintf('Seeds: %d\n',params.numSeeds);
fprintf('Trials: %d\n',params.numTrials);
fprintf('Channels: %d\n',params.numChannels);
fprintf('Sampling frequency: %g Hz\n',params.fs);
fprintf('Duration: %g seconds\n',params.durationSec);
fprintf('Analysis band: [%g %g] Hz\n',params.analysisBandHz(1),params.analysisBandHz(2));
fprintf('Residual cutoff: %.2f Hz\n\n',params.residualCutoffHz);

%% ------------------------------------------------------------------------
% External method setup
% -------------------------------------------------------------------------

external = setupExternalMethods(params);

fprintf('\nExternal method availability:\n');
fprintf('  MEMD available: %d\n',external.hasMEMD);
fprintf('  MVMD available: %d\n\n',external.hasMVMD);

%% ------------------------------------------------------------------------
% Methods
% -------------------------------------------------------------------------

methodList = { ...
    'TS-GC-EWD', ...
    'MEWT-like', ...
    'MEMD-full', ...
    'MVMD-autoK', ...
    'MVMD-oracleK', ...
    'MVMD-Ksweep-unsupervised'};

numMethods = numel(methodList);
numExperiments = 8;
numRowsMax = params.numSeeds * numExperiments * numMethods;

%% ------------------------------------------------------------------------
% Preallocate raw result rows
% -------------------------------------------------------------------------

emptyRow = makeEmptyRow();
rows(1:numRowsMax) = emptyRow;
rowID = 0;

rep = struct();
rep.ready = false;

%% ------------------------------------------------------------------------
% Main experiment loop
% -------------------------------------------------------------------------

for seed = 1:params.numSeeds

    for expID = 1:numExperiments

        data = makeSyntheticExperiment(expID,seed,params);
        Xone = squeeze(data.X(1,:,:));   % channels x samples, same trial for all methods

        fprintf('Seed %d/%d | Exp %d | %s | true signal K=%d | true boundaries=%s\n', ...
            seed,params.numSeeds,expID,data.name,data.trueK,vec2str(data.trueBoundariesHz,2));

        for im = 1:numMethods

            methodName = methodList{im};
            tStart = tic;

            try
                out = runComparisonMethod(methodName,data,Xone,params,external);
                out.Success = true;
                out.ErrorMessage = '';
            catch ME
                out = failedOutput(methodName,params);
                out.Success = false;
                out.ErrorMessage = ME.message;
            end

            out.Runtime_sec = toc(tStart);

            try
                met = computeAllMetrics(data,out,params);
            catch ME
                warning('Metric computation failed for %s seed %d exp %d: %s',methodName,seed,expID,ME.message);
                met = failedMetrics();
                out.Success = false;
                out.ErrorMessage = ['Metric failure: ' ME.message];
            end

            fprintf('  %-28s | success=%d | Ksig=%g | Ktot=%g | KErrSig=%g | residual=%g | bErr=%0.3f | mix=%0.3f | time=%0.2fs\n', ...
                methodName, ...
                out.Success, ...
                out.EstimatedK_signal, ...
                out.EstimatedK_total, ...
                abs(out.EstimatedK_signal-data.trueK), ...
                out.NumResidualModes, ...
                met.BoundaryErr_meanHz, ...
                met.ModeMixingIndex, ...
                out.Runtime_sec);

            rowID = rowID + 1;
            rows(rowID) = fillRow(seed,expID,data,methodName,out,met);

            if ~rep.ready && seed == 1 && expID == 8 && strcmp(methodName,'TS-GC-EWD') && out.Success
                rep.ready = true;
                rep.data = data;
                rep.tsOut = out;
            end

            if rep.ready && seed == 1 && expID == 8 && strcmp(methodName,'MEWT-like') && out.Success
                rep.mewtOut = out;
            end

            if rep.ready && seed == 1 && expID == 8 && strcmp(methodName,'MEMD-full') && out.Success
                rep.memdOut = out;
            end

            if rep.ready && seed == 1 && expID == 8 && strcmp(methodName,'MVMD-autoK') && out.Success
                rep.mvmdAutoOut = out;
            end

            if rep.ready && seed == 1 && expID == 8 && strcmp(methodName,'MVMD-oracleK') && out.Success
                rep.mvmdOracleOut = out;
            end
        end

        fprintf('\n');
    end
end

rows = rows(1:rowID);
rawT = struct2table(rows);

%% ------------------------------------------------------------------------
% Summary tables
% -------------------------------------------------------------------------

aggT = makeAggregatedTable(rawT);
autoKT = makeAutoKTable(rawT);
boundaryT = makeBoundaryTable(rawT);
modeMixingT = makeModeMixingTable(rawT);
runtimeT = makeRuntimeTable(rawT);
statsT = makeStatisticsTable(rawT);
baselineComparisonT = makeBaselineComparisonTable(rawT);
winLossT = makeWinLossTable(rawT);
claimSupportT = makeClaimSupportTable(rawT,autoKT,boundaryT,modeMixingT,baselineComparisonT,statsT);

fprintf('\n================ RAW TABLE PREVIEW ================\n');
disp(rawT(1:min(12,height(rawT)),:));

fprintf('\n================ AGGREGATED TABLE ================\n');
disp(aggT);

fprintf('\n================ AUTOK TABLE ================\n');
disp(autoKT);

fprintf('\n================ BOUNDARY TABLE ================\n');
disp(boundaryT);

fprintf('\n================ MODE MIXING TABLE ================\n');
disp(modeMixingT);

fprintf('\n================ RUNTIME TABLE ================\n');
disp(runtimeT);

fprintf('\n================ STATISTICS TABLE ================\n');
disp(statsT);

fprintf('\n================ BASELINE COMPARISON TABLE ================\n');
disp(baselineComparisonT);

fprintf('\n================ WIN/LOSS TABLE ================\n');
disp(winLossT);

fprintf('\n================ CLAIM SUPPORT TABLE ================\n');
disp(claimSupportT);

%% ------------------------------------------------------------------------
% Save output tables first
% -------------------------------------------------------------------------

outMat = fullfile(params.outRoot,'TSGCEWD_MEMD_MVMD_Kcount_fixed_results.mat');
outXlsx = fullfile(params.outRoot,'TSGCEWD_MEMD_MVMD_Kcount_fixed_results.xlsx');

if params.saveOutputs

    if exist(outXlsx,'file'); delete(outXlsx); end

    save(outMat,'rawT','aggT','autoKT','boundaryT','modeMixingT','runtimeT', ...
        'statsT','baselineComparisonT','winLossT','claimSupportT','params','external','-v7.3');

    try
        writetable(rawT,outXlsx,'Sheet','Raw');
        writetable(aggT,outXlsx,'Sheet','Aggregated');
        writetable(autoKT,outXlsx,'Sheet','AutoK');
        writetable(boundaryT,outXlsx,'Sheet','Boundary');
        writetable(modeMixingT,outXlsx,'Sheet','ModeMixing');
        writetable(runtimeT,outXlsx,'Sheet','Runtime');
        writetable(statsT,outXlsx,'Sheet','Statistics');
        writetable(baselineComparisonT,outXlsx,'Sheet','BaselineComparison');
        writetable(winLossT,outXlsx,'Sheet','WinLoss');
        writetable(claimSupportT,outXlsx,'Sheet','ClaimSupport');
    catch ME
        warning('Excel export failed: %s',ME.message);
    end
end

%% ------------------------------------------------------------------------
% Figures
% -------------------------------------------------------------------------

figureSaveT = table();

if params.saveFigures

    if ~exist(params.figRoot,'dir')
        mkdir(params.figRoot);
    end

    figs = cell(8,1);

    figs{1} = makeFigure1_decomposition(rep,params);
    figs{2} = makeFigure2_boundaries(rawT,rep,params);
    figs{3} = makeFigure3_autoK(autoKT,params);
    figs{4} = makeFigure4_boundary(boundaryT,params);
    figs{5} = makeFigure5_mixing(modeMixingT,params);
    figs{6} = makeFigure6_ifRecovery(modeMixingT,params);
    figs{7} = makeFigure7_runtime(runtimeT,params);
    figs{8} = makeFigure8_nuisanceSummary(rawT,params);

    figNames = { ...
        'Figure1_representative_decomposition_Kfixed', ...
        'Figure2_boundary_comparison_Kfixed', ...
        'Figure3_signal_K_rates_Kfixed', ...
        'Figure4_boundary_error_Kfixed', ...
        'Figure5_mode_mixing_Kfixed', ...
        'Figure6_IF_and_recovery_Kfixed', ...
        'Figure7_runtime_Kfixed', ...
        'Figure8_nuisance_summary_Kfixed'};

    figureRows = {};

    for iFig = 1:numel(figs)

        basePath = fullfile(params.figRoot,figNames{iFig});

        if isempty(figs{iFig}) || ~isgraphics(figs{iFig},'figure')
            figureRows(end+1,:) = {figNames{iFig},false,false,false,'figure handle missing'}; %#ok<AGROW>
            continue;
        end

        status = saveFigSafe(figs{iFig},basePath,params);

        figureRows(end+1,:) = { ...
            figNames{iFig}, ...
            status.PNG, ...
            status.PDF, ...
            status.FIG, ...
            status.Message}; %#ok<AGROW>

        if params.closeFiguresAfterSaving
            try
                close(figs{iFig});
            catch
            end
        end
    end

    figureSaveT = cell2table(figureRows, ...
        'VariableNames',{'FigureName','PNG_saved','PDF_saved','FIG_saved','Message'});

    fprintf('\n================ FIGURE SAVE TABLE ================\n');
    disp(figureSaveT);
end

%% ------------------------------------------------------------------------
% Append figure status to saved files
% -------------------------------------------------------------------------

if params.saveOutputs && exist('figureSaveT','var') && ~isempty(figureSaveT)

    try
        writetable(figureSaveT,outXlsx,'Sheet','FigureFiles');
    catch ME
        warning('Could not write FigureFiles sheet: %s',ME.message);
    end

    try
        save(outMat,'figureSaveT','-append');
    catch ME
        warning('Could not append figureSaveT to MAT file: %s',ME.message);
    end
end

%% ------------------------------------------------------------------------
% Strict conclusion
% -------------------------------------------------------------------------

fprintf('\n============================================================\n');
fprintf('STRICT SCIENTIFIC CONCLUSION - K COUNT FIXED\n');
fprintf('============================================================\n');

printStrictConclusion(claimSupportT,baselineComparisonT,autoKT,boundaryT,modeMixingT);

if params.saveOutputs
    fprintf('\nResults saved to:\n  %s\n',params.outRoot);
    fprintf('Figures saved to:\n  %s\n',params.figRoot);
    diary off;
end

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function row = makeEmptyRow()

row = struct();

row.Seed = NaN;
row.ExpID = NaN;
row.ExpName = '';
row.Method = '';
row.Success = false;
row.ErrorMessage = '';

row.TrueK = NaN;

% Backward-compatible columns mirror signal-based values only.
row.EstimatedK = NaN;
row.KError = NaN;
row.KExact = NaN;
row.OverDecomposition = NaN;
row.UnderDecomposition = NaN;

% Explicit corrected K-counting columns
row.EstimatedK_signal = NaN;
row.EstimatedK_total = NaN;
row.NumFilters_total = NaN;
row.NumSignalModes = NaN;
row.NumResidualModes = NaN;
row.KError_signal = NaN;
row.KExact_signal = NaN;
row.OverDecomposition_signal = NaN;
row.UnderDecomposition_signal = NaN;

row.FallbackUsed = NaN;
row.NumDetectedPeaks = NaN;
row.PeakAnchorsHz = '';
row.BoundariesHz = '';
row.BoundarySource = '';

row.BoundaryErr_meanHz = NaN;
row.BoundaryErr_medianHz = NaN;
row.BoundaryErr_maxHz = NaN;

row.MatchedModeCorr = NaN;
row.ModeRecoveryScore = NaN;
row.IF_RMSE_Hz = NaN;
row.JIA_Error = NaN;
row.SpectralLeakage = NaN;
row.ModeMixingIndex = NaN;
row.OrthogonalityIndex = NaN;
row.EnergyConcentration = NaN;
row.TrueModePreservation = NaN;
row.NuisanceIntoTrueModes = NaN;

row.RecSNR_dB = NaN;
row.RelativeReconstructionError = NaN;
row.Runtime_sec = NaN;
end

function row = fillRow(seed,expID,data,methodName,out,met)

row = makeEmptyRow();

row.Seed = seed;
row.ExpID = expID;
row.ExpName = data.name;
row.Method = methodName;
row.Success = logical(out.Success);
row.ErrorMessage = out.ErrorMessage;

row.TrueK = data.trueK;

row.EstimatedK_signal = out.EstimatedK_signal;
row.EstimatedK_total = out.EstimatedK_total;
row.NumFilters_total = out.NumFilters_total;
row.NumSignalModes = out.NumSignalModes;
row.NumResidualModes = out.NumResidualModes;

row.KError_signal = abs(out.EstimatedK_signal - data.trueK);
row.KExact_signal = double(row.KError_signal == 0);
row.OverDecomposition_signal = max(0,out.EstimatedK_signal - data.trueK);
row.UnderDecomposition_signal = max(0,data.trueK - out.EstimatedK_signal);

% Old columns now mirror signal-based values only.
row.EstimatedK = row.EstimatedK_signal;
row.KError = row.KError_signal;
row.KExact = row.KExact_signal;
row.OverDecomposition = row.OverDecomposition_signal;
row.UnderDecomposition = row.UnderDecomposition_signal;

row.FallbackUsed = double(out.FallbackUsed);
row.NumDetectedPeaks = out.NumDetectedPeaks;
row.PeakAnchorsHz = vec2str(out.PeakAnchorsHz,2);
row.BoundariesHz = vec2str(out.BoundariesHz,2);
row.BoundarySource = out.BoundarySource;

row.BoundaryErr_meanHz = met.BoundaryErr_meanHz;
row.BoundaryErr_medianHz = met.BoundaryErr_medianHz;
row.BoundaryErr_maxHz = met.BoundaryErr_maxHz;

row.MatchedModeCorr = met.MatchedModeCorr;
row.ModeRecoveryScore = met.ModeRecoveryScore;
row.IF_RMSE_Hz = met.IF_RMSE_Hz;
row.JIA_Error = met.JIA_Error;
row.SpectralLeakage = met.SpectralLeakage;
row.ModeMixingIndex = met.ModeMixingIndex;
row.OrthogonalityIndex = met.OrthogonalityIndex;
row.EnergyConcentration = met.EnergyConcentration;
row.TrueModePreservation = met.TrueModePreservation;
row.NuisanceIntoTrueModes = met.NuisanceIntoTrueModes;

row.RecSNR_dB = met.RecSNR_dB;
row.RelativeReconstructionError = met.RelativeReconstructionError;
row.Runtime_sec = out.Runtime_sec;
end

function external = setupExternalMethods(params)

external = struct();
external.hasMEMD = false;
external.hasMVMD = false;

methodRoot = fullfile(pwd,'methods');
mvmdDir = fullfile(methodRoot,'MVMD');
memdDir = fullfile(methodRoot,'MEMD');

if ~exist(methodRoot,'dir'); mkdir(methodRoot); end
if ~exist(mvmdDir,'dir'); mkdir(mvmdDir); end
if ~exist(memdDir,'dir'); mkdir(memdDir); end

mvmdZip = fullfile(pwd,'MVMD_ver1.m.zip');
memdZip = fullfile(pwd,'MEMD_Supplement.zip');

if ~exist(mvmdZip,'file')
    alt = fullfile('/mnt/data','MVMD_ver1.m.zip');
    if exist(alt,'file'); mvmdZip = alt; end
end

if ~exist(memdZip,'file')
    alt = fullfile('/mnt/data','MEMD_Supplement.zip');
    if exist(alt,'file'); memdZip = alt; end
end

if exist(mvmdZip,'file')
    try
        unzip(mvmdZip,mvmdDir);
    catch ME
        warning('Could not unzip MVMD zip: %s',ME.message);
    end
else
    warning('MVMD_ver1.m.zip not found.');
end

if exist(memdZip,'file')
    try
        unzip(memdZip,memdDir);
    catch ME
        warning('Could not unzip MEMD zip: %s',ME.message);
    end
else
    warning('MEMD_Supplement.zip not found.');
end

mvmdOld = findFileByName(mvmdDir,'MVMD_ver1.m');
mvmdNew = findFileByName(mvmdDir,'MVMD_new.m');

if ~isempty(mvmdOld) && isempty(mvmdNew)
    try
        copyfile(mvmdOld,fullfile(fileparts(mvmdOld),'MVMD_new.m'));
    catch ME
        warning('Could not copy MVMD_ver1.m to MVMD_new.m: %s',ME.message);
    end
end

addpath(genpath(mvmdDir));
addpath(genpath(memdDir));

external.mvmdDir = mvmdDir;
external.memdDir = memdDir;
external.hasMVMD = exist('MVMD_new','file') == 2;
external.hasMEMD = exist('memd','file') == 2;

if ~external.hasMVMD
    warning('MVMD_new.m not found. MVMD methods will be recorded as failed.');
end

if ~external.hasMEMD
    warning('memd.m not found. MEMD-full will be recorded as failed.');
end
end

function fpath = findFileByName(rootDir,fileName)

fpath = '';

if ~exist(rootDir,'dir')
    return;
end

d = dir(rootDir);

for i = 1:numel(d)
    if d(i).isdir
        nm = d(i).name;
        if strcmp(nm,'.') || strcmp(nm,'..')
            continue;
        end

        fpath = findFileByName(fullfile(rootDir,nm),fileName);

        if ~isempty(fpath)
            return;
        end
    else
        if strcmpi(d(i).name,fileName)
            fpath = fullfile(rootDir,d(i).name);
            return;
        end
    end
end
end

function data = makeSyntheticExperiment(expID,seed,params)

rng(1000*expID + seed);

fs = params.fs;
t = 0:1/fs:(params.durationSec-1/fs);
N = numel(t);
R = params.numTrials;
M = params.numChannels;

switch expID
    case 1
        name = 'Clean separated AM-FM modes';
        centres = [8 20 32];
        trueB = [0 13 25 45 fs/2];
        ampBase = [1.00 0.75 0.45];

    case 2
        name = 'Closely spaced AM-FM modes';
        centres = [8 13.5 22];
        trueB = [0 11 18 45 fs/2];
        ampBase = [1.00 0.85 0.55];

    case 3
        name = 'Multichannel mixing with phases';
        centres = [8 20 32];
        trueB = [0 13 25 45 fs/2];
        ampBase = [0.95 0.95 0.55];

    case 4
        name = 'Cross-channel interference and common artefact';
        centres = [8 14 21 34];
        trueB = [0 11.5 16.5 27.5 45 fs/2];
        ampBase = [0.90 0.75 0.70 0.38];

    case 5
        name = 'MI-like mu/beta ERD synthetic signal';
        centres = [6 11 20];
        trueB = [0 8 15 45 fs/2];
        ampBase = [0.65 1.00 0.80];

    case 6
        name = 'Coherent weak source plus strong incoherent nuisance';
        centres = [8 20 32];
        trueB = [0 14 26 45 fs/2];
        ampBase = [0.45 0.80 1.10];

    case 7
        name = 'Trial-unstable high-power nuisance';
        centres = [8 20 32];
        trueB = [0 14 26 45 fs/2];
        ampBase = [0.55 0.85 1.20];

    case 8
        name = 'Channel-local nuisance with nonstationary drift';
        centres = [8 20 32];
        trueB = [0 14 26 45 fs/2];
        ampBase = [0.60 0.90 0.95];

    otherwise
        error('Unknown experiment.');
end

K = numel(centres);

X = zeros(R,M,N);
trueModes = zeros(M,K,N,R);
trueIF = zeros(K,N);
trueJIA = zeros(K,N);

baseGain = abs(0.7 + 0.4*randn(M,K));
basePhase = 2*pi*rand(M,K);

for k = 1:K
    modRate = 0.08 + 0.04*k;
    trueIF(k,:) = centres(k) + 0.35*(1+0.15*k)*sin(2*pi*modRate*t + 0.3*k);
end

phi = zeros(K,N);

for k = 1:K
    phi(k,:) = 2*pi*cumsum(trueIF(k,:))/fs;
end

for r = 1:R

    trialX = zeros(M,N);
    trialModes = zeros(M,K,N);

    for k = 1:K

        A = ampBase(k) * (1 + 0.20*sin(2*pi*(0.12+0.03*k)*t + 0.2*k));

        if expID == 5
            erd = 1 - 0.45*exp(-0.5*((t-5.0)/1.3).^2);
            if k == 2 || k == 3
                A = A .* erd;
            end
        end

        if expID == 7 && k == K
            A = A .* (0.40 + 1.20*rand);
        end

        trialPhaseJitter = 0.05*randn;

        for m = 1:M

            g = baseGain(m,k) * (1 + 0.04*randn);
            ph = basePhase(m,k) + trialPhaseJitter + 0.03*randn;

            if expID == 6 && k == K
                ph = 2*pi*rand;
                g = g * (1.2 + 0.5*rand);
            end

            if expID == 8 && k == K
                if m <= round(M/2)
                    g = 0.20*g;
                else
                    g = 1.60*g;
                end
            end

            comp = g .* A .* sin(phi(k,:) + ph);
            trialModes(m,k,:) = comp;
            trialX(m,:) = trialX(m,:) + comp;
        end
    end

    if expID == 4
        commonArtifact = 0.25*sin(2*pi*(37 + 0.5*sin(2*pi*0.1*t)).*t + rand*2*pi);
        trialX = trialX + repmat(commonArtifact,M,1);
    end

    if expID == 8
        for m = round(M/2)+1:M
            drift = 0.18*sin(2*pi*(14 + 0.4*sin(2*pi*0.08*t)).*t + rand*2*pi);
            trialX(m,:) = trialX(m,:) + drift;
        end
    end

    noise = 0.035*randn(M,N);
    trialX = trialX + noise;

    for m = 1:M
        trialX(m,:) = trialX(m,:) - mean(trialX(m,:));
        trialX(m,:) = trialX(m,:) ./ (std(trialX(m,:)) + eps);
    end

    X(r,:,:) = trialX;
    trueModes(:,:,:,r) = trialModes;
end

for k = 1:K
    tmp = squeeze(trueModes(:,k,:,1));
    trueJIA(k,:) = sqrt(mean(tmp.^2,1));
    trueJIA(k,:) = trueJIA(k,:) ./ (max(trueJIA(k,:)) + eps);
end

data = struct();
data.expID = expID;
data.name = name;
data.t = t;
data.X = X;
data.trueModes = trueModes;
data.trueIF = trueIF;
data.trueJIA = trueJIA;
data.trueK = K;
data.centresHz = centres;
data.trueBoundariesHz = trueB;
end

function out = runComparisonMethod(methodName,data,Xone,params,external)

switch methodName

    case 'TS-GC-EWD'
        out = runEWTmethod(data.X,Xone,params,'TS-GC-EWD');

    case 'MEWT-like'
        out = runEWTmethod(data.X,Xone,params,'MEWT-like');

    case 'MEMD-full'
        if ~external.hasMEMD
            error('MEMD is unavailable.');
        end
        out = runMEMDWrapper(Xone,params);

    case 'MVMD-autoK'
        if ~external.hasMVMD
            error('MVMD is unavailable.');
        end
        temp = estimateKforMVMD(data.X,params);
        out = runMVMDWrapper(Xone,temp.Ksig,params,'MVMD-autoK','derived-from-centres');
        out.PeakAnchorsHz = temp.PeakAnchorsHz;
        out.NumDetectedPeaks = temp.NumDetectedPeaks;
        out.FallbackUsed = temp.FallbackUsed;

    case 'MVMD-oracleK'
        if ~external.hasMVMD
            error('MVMD is unavailable.');
        end
        out = runMVMDWrapper(Xone,data.trueK,params,'MVMD-oracleK','oracleK-derived-from-centres');

    case 'MVMD-Ksweep-unsupervised'
        if ~external.hasMVMD
            error('MVMD is unavailable.');
        end
        out = runMVMDKsweep(Xone,params);

    otherwise
        error('Unknown comparison method.');
end
end

function out = runEWTmethod(Xall,Xone,params,methodName)

evidence = computeEvidence(Xall,params.fs,params);

if strcmp(methodName,'TS-GC-EWD')

    p = evidence.pbar;
    g = evidence.kappa;
    s = evidence.stab;

    curve = makeConsensus(p,g,s,params);
    [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(evidence.freqHz,p,g,s,curve,params,'TS');
    boundaries = selectSVMB(evidence.freqHz,curve,p,g,s,peaks,params);
    boundarySource = 'learned-CS-PMD-SVMB';

elseif strcmp(methodName,'MEWT-like')

    p = evidence.pbar;
    g = zeros(size(p));
    s = ones(size(p));

    curve = p;
    [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(evidence.freqHz,p,g,s,curve,params,'MeanOnly');
    boundaries = selectSimpleMin(evidence.freqHz,curve,peaks,params);
    boundarySource = 'learned-mean-spectrum';

else
    error('Unknown EWT method.');
end

% ---------------------------------------------------------------------
% CRITICAL K-COUNTING FIX
%
% peaks = detected signal peak anchors.
% Ksig  = number of detected signal peaks.
%
% boundaries are forced to:
%     [0, learned signal boundaries..., residualCutoffHz, fs/2]
%
% The final band [residualCutoffHz, fs/2] is residual/noise and is NOT
% counted as signal K.
% ---------------------------------------------------------------------

peaks = peaks(:).';
Ksig = numel(peaks);

boundaries = enforceResidualBoundary(boundaries,params);

filters = buildTightFilters(boundaries,params.fs,size(Xone,2));
Yall = applyFilters(Xone,filters);       % filters x channels x samples

numFiltersTotal = size(Yall,1);

if hasStructuralResidual(boundaries,params)
    signalIdx = 1:min(Ksig,numFiltersTotal-1);
    residualIdx = numFiltersTotal;
else
    signalIdx = 1:min(Ksig,numFiltersTotal);
    residualIdx = [];
end

SignalModes = Yall(signalIdx,:,:);

if isempty(residualIdx)
    ResidualModes = zeros(0,size(Yall,2),size(Yall,3));
else
    ResidualModes = Yall(residualIdx,:,:);
end

centresSignal = estimateModeCentres(SignalModes,params.fs,params);
centresAll = estimateModeCentres(Yall,params.fs,params);

out = standardOutput(methodName);

out.SignalModes = SignalModes;
out.ResidualModes = ResidualModes;
out.AllModes = Yall;

out.EstimatedK_signal = Ksig;
out.EstimatedK_total = numFiltersTotal;
out.NumFilters_total = numFiltersTotal;
out.NumSignalModes = size(SignalModes,1);
out.NumResidualModes = size(ResidualModes,1);

% Backward-compatible fields mirror signal-based values only.
out.Modes = SignalModes;
out.EstimatedK = out.EstimatedK_signal;
out.CentreHz = centresSignal(:).';

out.PeakAnchorsHz = peaks;
out.NumDetectedPeaks = sel.numDetectedPeaks;
out.FallbackUsed = double(sel.fallbackUsed);

out.BoundariesHz = boundaries(:).';
out.BoundarySource = boundarySource;
out.CentreHz_signal = centresSignal(:).';
out.CentreHz_all = centresAll(:).';

out.Success = true;
end

function boundaries = enforceResidualBoundary(boundaries,params)

boundaries = unique(sort(boundaries(:).'));

if isempty(boundaries) || abs(boundaries(1)) > 1e-8
    boundaries = unique(sort([0 boundaries]));
end

if ~any(abs(boundaries - params.residualCutoffHz) < 1e-8)
    boundaries = unique(sort([boundaries params.residualCutoffHz]));
end

if ~any(abs(boundaries - params.fs/2) < 1e-8)
    boundaries = unique(sort([boundaries params.fs/2]));
end

boundaries(boundaries < 0) = [];
boundaries(boundaries > params.fs/2) = [];

boundaries = unique(sort(boundaries(:).'));
end

function tf = hasStructuralResidual(boundaries,params)

boundaries = sort(boundaries(:).');

tf = false;

if numel(boundaries) < 2
    return;
end

tf = abs(boundaries(end) - params.fs/2) < 1e-6 && ...
     any(abs(boundaries(1:end-1) - params.residualCutoffHz) < 1e-6);
end

function temp = estimateKforMVMD(Xall,params)

evidence = computeEvidence(Xall,params.fs,params);
curve = makeConsensus(evidence.pbar,evidence.kappa,evidence.stab,params);

[peaks,Ksig,sel] = estimateKandPeaks_CSPMD( ...
    evidence.freqHz,evidence.pbar,evidence.kappa,evidence.stab,curve,params,'TS');

temp.Ksig = Ksig;
temp.PeakAnchorsHz = peaks(:).';
temp.NumDetectedPeaks = sel.numDetectedPeaks;
temp.FallbackUsed = double(sel.fallbackUsed);
end

function out = runMVMDWrapper(Xone,K,params,methodName,boundarySource)

if nargin < 4
    methodName = 'MVMD-autoK';
end

if nargin < 5
    boundarySource = 'derived-from-centres';
end

Xone = orientChannelsBySamples(Xone);

[u,~,~] = MVMD_new(Xone,params.mvmdAlpha,params.mvmdTau,K,params.mvmdDC,params.mvmdInit,params.mvmdTol);

if ndims(u) ~= 3
    error('Unexpected MVMD output dimensions.');
end

sz = size(u);

if sz(1) == K
    Y = permute(u,[1 3 2]);      % mode x channel x sample
elseif sz(2) == K
    Y = permute(u,[2 3 1]);
else
    error('Cannot infer MVMD output orientation.');
end

centres = estimateModeCentres(Y,params.fs,params);
boundaries = deriveBoundariesFromCentres(centres,params);

out = standardOutput(methodName);

out.SignalModes = Y;
out.ResidualModes = zeros(0,size(Y,2),size(Y,3));
out.AllModes = Y;

out.Modes = Y;
out.EstimatedK = size(Y,1);
out.CentreHz = centres(:).';

out.EstimatedK_signal = size(Y,1);
out.EstimatedK_total = size(Y,1);
out.NumFilters_total = size(Y,1);
out.NumSignalModes = size(Y,1);
out.NumResidualModes = 0;

out.PeakAnchorsHz = centres(:).';
out.NumDetectedPeaks = numel(centres);
out.FallbackUsed = 0;

out.BoundariesHz = boundaries(:).';
out.BoundarySource = boundarySource;
out.CentreHz_signal = centres(:).';
out.CentreHz_all = centres(:).';

out.Success = true;
end

function out = runMVMDKsweep(Xone,params)

bestScore = inf;
bestOut = [];

for K = params.mvmdKsweep
    try
        cand = runMVMDWrapper(Xone,K,params,'MVMD-Ksweep-unsupervised','ksweep-derived-from-centres');
        score = unsupervisedMVMDScore(Xone,cand,params);

        if score < bestScore
            bestScore = score;
            bestOut = cand;
        end
    catch
    end
end

if isempty(bestOut)
    error('All MVMD K-sweep runs failed.');
end

out = bestOut;
out.Method = 'MVMD-Ksweep-unsupervised';
out.BoundarySource = 'ksweep-derived-from-centres';
end

function score = unsupervisedMVMDScore(Xone,out,params)

Xone = orientChannelsBySamples(Xone);
Y = out.SignalModes;

Xrec = squeeze(sum(Y,1));

if size(Xrec,1) ~= size(Xone,1)
    Xrec = Xrec.';
end

recErr = norm(Xone(:)-Xrec(:))^2/(norm(Xone(:))^2+eps);
oi = computeOrthogonalityIndex(Y);
leak = computeMeanSpectralLeakage(Y,out.CentreHz_signal,params);
red = computeModeRedundancy(Y);

score = 0.45*recErr + 0.25*leak + 0.20*red + 0.10*oi + 0.03*size(Y,1);
end

function out = runMEMDWrapper(Xone,params)

Xone = orientChannelsBySamples(Xone);
Xtc = Xone.';     % time x channels

try
    q = memd(Xtc,params.memdDirections,params.memdStopCriterion);
catch
    try
        q = memd(Xtc,params.memdDirections);
    catch
        q = memd(Xtc);
    end
end

if ndims(q) ~= 3
    error('Unexpected MEMD output dimensions.');
end

sz = size(q);

if sz(1) == size(Xone,1)
    Yall = permute(q,[2 1 3]);      % mode x channel x sample
elseif sz(3) == size(Xone,1)
    Yall = permute(q,[2 3 1]);
else
    error('Cannot infer MEMD output orientation.');
end

centresAll = estimateModeCentres(Yall,params.fs,params);
signalIdx = centresAll >= params.analysisBandHz(1) & centresAll <= params.residualCutoffHz;

if ~any(signalIdx)
    signalIdx = true(size(centresAll));
end

SignalModes = Yall(signalIdx,:,:);
ResidualModes = Yall(~signalIdx,:,:);

centresSignal = centresAll(signalIdx);
boundaries = deriveBoundariesFromCentres(centresSignal,params);

out = standardOutput('MEMD-full');

out.SignalModes = SignalModes;
out.ResidualModes = ResidualModes;
out.AllModes = Yall;

out.Modes = SignalModes;
out.EstimatedK = size(SignalModes,1);
out.CentreHz = centresSignal(:).';

out.EstimatedK_signal = size(SignalModes,1);
out.EstimatedK_total = size(Yall,1);
out.NumFilters_total = size(Yall,1);
out.NumSignalModes = size(SignalModes,1);
out.NumResidualModes = size(ResidualModes,1);

out.PeakAnchorsHz = centresSignal(:).';
out.NumDetectedPeaks = numel(centresSignal);
out.FallbackUsed = 0;

out.BoundariesHz = boundaries(:).';
out.BoundarySource = 'derived-from-centres';
out.CentreHz_signal = centresSignal(:).';
out.CentreHz_all = centresAll(:).';

out.Success = true;
end

function out = standardOutput(methodName)

out = struct();

out.Method = methodName;

out.Modes = [];
out.SignalModes = [];
out.ResidualModes = [];
out.AllModes = [];

out.EstimatedK = NaN;
out.EstimatedK_signal = NaN;
out.EstimatedK_total = NaN;
out.NumFilters_total = NaN;
out.NumSignalModes = NaN;
out.NumResidualModes = NaN;

out.PeakAnchorsHz = [];
out.NumDetectedPeaks = NaN;
out.FallbackUsed = NaN;

out.BoundariesHz = [];
out.BoundarySource = '';

out.CentreHz = [];
out.CentreHz_signal = [];
out.CentreHz_all = [];

out.Success = false;
out.ErrorMessage = '';
out.Runtime_sec = NaN;
end

function out = failedOutput(methodName,params)

N = params.fs * params.durationSec;

out = standardOutput(methodName);

out.Modes = zeros(0,params.numChannels,N);
out.SignalModes = out.Modes;
out.ResidualModes = zeros(0,params.numChannels,N);
out.AllModes = out.Modes;

out.EstimatedK = NaN;
out.EstimatedK_signal = NaN;
out.EstimatedK_total = NaN;
out.NumFilters_total = NaN;
out.NumSignalModes = NaN;
out.NumResidualModes = NaN;

out.PeakAnchorsHz = [];
out.NumDetectedPeaks = NaN;
out.FallbackUsed = 1;
out.BoundariesHz = [];
out.BoundarySource = 'failed';
out.CentreHz = [];
out.CentreHz_signal = [];
out.CentreHz_all = [];
out.Success = false;
out.ErrorMessage = '';
out.Runtime_sec = NaN;
end

function evidence = computeEvidence(X,fs,params)

[R,M,N] = size(X);

nfft = 2^nextpow2(N);
freq = (0:nfft-1)*(fs/nfft);
pos = freq <= fs/2;
freqHz = freq(pos).';

F = complex(zeros(R,M,numel(freqHz)));

for r = 1:R
    for m = 1:M
        x = squeeze(X(r,m,:)).';
        Xf = fft(x,nfft);
        F(r,m,:) = Xf(pos);
    end
end

P = abs(F).^2;
Pnorm = zeros(size(P));

for r = 1:R
    for m = 1:M
        tmp = squeeze(P(r,m,:));
        Pnorm(r,m,:) = tmp ./ (sum(tmp)+eps);
    end
end

pbar = squeeze(mean(mean(Pnorm,1),2));
pbar = pbar(:);

kappa = zeros(numel(freqHz),1);

for i = 1:numel(freqHz)
    A = squeeze(F(:,:,i));      % trials x channels
    S = (A' * A) / R;           % correct Hermitian cross-spectral matrix
    S = (S + S') / 2;
    ev = eig(S);
    kappa(i) = max(real(ev))/(real(trace(S))+eps);
end

Ptrial = squeeze(mean(Pnorm,2));  % trials x freq
mu = mean(Ptrial,1).';
sd = std(Ptrial,0,1).';
cv = sd ./ (mu+eps);
stab = 1 ./ (1+cv);

df = mean(diff(freqHz));
smBins = max(3,round(0.35/df));

if mod(smBins,2) == 0
    smBins = smBins + 1;
end

evidence.freqHz = freqHz;
evidence.pbar = normCurve(movmean(pbar,smBins));
evidence.kappa = normCurve(movmean(kappa,smBins));
evidence.stab = normCurve(movmean(stab,smBins));
end

function curve = makeConsensus(p,g,s,params)

p = normCurve(p(:));
g = normCurve(g(:));
s = normCurve(s(:));

curve = (p.^params.powerExp) .* ...
    ((params.consensusFloor + g).^params.coherenceExp) .* ...
    ((params.consensusFloor + s).^params.stabilityExp);

curve = normCurve(curve);
end

function [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(freqHz,pbar,kappa,stab,curve,params,modeName)

sel = struct();
sel.fallbackUsed = false;
sel.numDetectedPeaks = 0;

freqHz = freqHz(:);
pbar = normCurve(pbar(:));
kappa = normCurve(kappa(:));
stab = normCurve(stab(:));
curve = normCurve(curve(:));

bandIdx = freqHz >= params.analysisBandHz(1) & freqHz <= params.analysisBandHz(2);

f = freqHz(bandIdx);
p = pbar(bandIdx);
g = kappa(bandIdx);
s = stab(bandIdx);
q = curve(bandIdx);

if strcmp(modeName,'TS')
    support = normCurve(0.45*q + 0.20*p + 0.20*g + 0.15*s);
elseif strcmp(modeName,'MeanOnly')
    support = normCurve(0.75*q + 0.25*p);
else
    support = normCurve(0.55*q + 0.25*p + 0.20*g);
end

df = mean(diff(f));

allCandF = [];
allCandH = [];

for sc = params.persistenceScalesHz

    bins = max(3,round(sc/df));

    if mod(bins,2) == 0
        bins = bins + 1;
    end

    sm = normCurve(movmean(support,bins));
    idx = localPeaks(sm);

    if ~isempty(idx)
        allCandF = [allCandF; f(idx(:))]; %#ok<AGROW>
        allCandH = [allCandH; sm(idx(:))]; %#ok<AGROW>
    end
end

if isempty(allCandF)
    sel.fallbackUsed = true;
    Ksig = 3;
    peaks = evidenceClusterPeaks(f,support,Ksig);
    sel.numDetectedPeaks = numel(peaks);
    return;
end

candidates = clusterCandidates(allCandF,allCandH,f,params);
candidates = scoreCandidates(candidates,f,p,g,s,q,support);

if isempty(candidates.freq)
    sel.fallbackUsed = true;
    Ksig = 3;
    peaks = evidenceClusterPeaks(f,support,Ksig);
    sel.numDetectedPeaks = numel(peaks);
    return;
end

allCandidatesBeforeReject = candidates;

candidates = rejectWeakCandidates(candidates,params);
candidates = mergeShallowSplits(candidates,f,support,params);

if isempty(candidates.freq)
    sel.fallbackUsed = true;
    Ksig = 3;
    peaks = evidenceClusterPeaks(f,support,Ksig);
    sel.numDetectedPeaks = numel(peaks);
    return;
end

candidates = enforceMinDistance(candidates,params.minPeakDistanceHz);

if params.enableCoverageRescue
    candidates = coverageRescue(candidates,allCandidatesBeforeReject,f,support,params);
end

if numel(candidates.freq) > params.preferredMaxSignalK
    [~,ord] = sort(candidates.quality,'descend');
    keep = ord(1:params.preferredMaxSignalK);
    candidates = subsetCandidates(candidates,keep);
end

candidates = sortCandidatesByFreq(candidates);

Ksig = numel(candidates.freq);

if Ksig < params.minSignalK
    sel.fallbackUsed = true;
    Ksig = params.minSignalK;
    peaks = evidenceClusterPeaks(f,support,Ksig);
else
    peaks = candidates.freq(:).';
end

Ksig = max(params.minSignalK,min(params.maxSignalK,Ksig));
peaks = sort(peaks(:).');

if numel(peaks) ~= Ksig
    peaks = evidenceClusterPeaks(f,support,Ksig);
end

sel.numDetectedPeaks = numel(peaks);
end

function idx = localPeaks(x)

x = x(:);
idx = find(x(2:end-1) > x(1:end-2) & x(2:end-1) >= x(3:end)) + 1;
end

function cand = clusterCandidates(candF,candH,f,params)

candF = candF(:);
candH = candH(:);

[candF,ord] = sort(candF);
candH = candH(ord);

groups = {};
current = 1;

for i = 2:numel(candF)
    if abs(candF(i)-candF(current)) <= params.candidateMergeHz
        continue;
    else
        groups{end+1} = current:i-1; %#ok<AGROW>
        current = i;
    end
end

groups{end+1} = current:numel(candF);

freq = [];
height = [];
persistence = [];

for gID = 1:numel(groups)
    ids = groups{gID};
    ff = candF(ids);
    hh = candH(ids);

    [~,mx] = max(hh);
    freq(end+1) = ff(mx); %#ok<AGROW>
    height(end+1) = hh(mx); %#ok<AGROW>
    persistence(end+1) = numel(ids); %#ok<AGROW>
end

good = freq > min(f)+params.edgeRejectHz & freq < max(f)-params.edgeRejectHz;

cand.freq = freq(good);
cand.height = height(good);
cand.persistence = persistence(good);
cand.prominence = zeros(size(cand.freq));
cand.quality = zeros(size(cand.freq));
end

function cand = scoreCandidates(cand,f,p,g,s,q,support)

if isempty(cand.freq)
    return;
end

f = f(:);
support = normCurve(support(:));
p = normCurve(p(:));
g = normCurve(g(:));
s = normCurve(s(:));
q = normCurve(q(:));

maxPers = max(cand.persistence);
df = mean(diff(f));

prom = zeros(size(cand.freq));
quality = zeros(size(cand.freq));

for i = 1:numel(cand.freq)

    [~,ii] = min(abs(f-cand.freq(i)));

    halfWin = max(2,round(4/df));
    left = max(1,ii-halfWin);
    right = min(numel(f),ii+halfWin);

    localMin = min(support(left:right));
    prom(i) = max(0,support(ii)-localMin);

    persScore = cand.persistence(i)/max(maxPers,1);
    ampScore = support(ii);
    cohScore = g(ii);
    stabScore = s(ii);
    powerScore = p(ii);
    consScore = q(ii);

    quality(i) = 0.25*ampScore + ...
                 0.22*prom(i) + ...
                 0.18*persScore + ...
                 0.14*cohScore + ...
                 0.11*stabScore + ...
                 0.05*powerScore + ...
                 0.05*consScore;
end

cand.prominence = prom;
cand.quality = normCurve(quality(:)).';
end

function cand = rejectWeakCandidates(cand,params)

if isempty(cand.freq)
    return;
end

maxQ = max(cand.quality);
keep = cand.quality >= max(params.minPeakQualityAbs,params.weakPeakQualityFrac*maxQ);
cand = subsetCandidates(cand,find(keep));
end

function cand = mergeShallowSplits(cand,f,support,params)

if numel(cand.freq) <= 1
    return;
end

cand = sortCandidatesByFreq(cand);
f = f(:);
support = normCurve(support(:));

changed = true;

while changed && numel(cand.freq) > params.minSignalK

    changed = false;
    n = numel(cand.freq);

    for i = 1:n-1

        lp = cand.freq(i);
        rp = cand.freq(i+1);

        idxBetween = f > lp & f < rp;

        if ~any(idxBetween)
            continue;
        end

        [~,li] = min(abs(f-lp));
        [~,ri] = min(abs(f-rp));

        hLeft = support(li);
        hRight = support(ri);
        valley = min(support(idxBetween));

        splitDepth = (min(hLeft,hRight)-valley)/(min(hLeft,hRight)+eps);

        tooClose = abs(rp-lp) < params.minPeakDistanceHz;
        shallow = splitDepth < params.shallowSplitRatio;

        if tooClose || shallow
            if cand.quality(i) >= cand.quality(i+1)
                removeIdx = i+1;
            else
                removeIdx = i;
            end

            keep = true(1,numel(cand.freq));
            keep(removeIdx) = false;
            cand = subsetCandidates(cand,find(keep));
            changed = true;
            break;
        end
    end
end
end

function cand = enforceMinDistance(cand,minDistHz)

if numel(cand.freq) <= 1
    return;
end

[~,ord] = sort(cand.quality,'descend');
selected = [];

for i = 1:numel(ord)
    idx = ord(i);
    f0 = cand.freq(idx);

    if isempty(selected)
        selected = idx;
    else
        if all(abs(f0-cand.freq(selected)) >= minDistHz)
            selected(end+1) = idx; %#ok<AGROW>
        end
    end
end

cand = subsetCandidates(cand,selected);
cand = sortCandidatesByFreq(cand);
end

function cand = coverageRescue(cand,allCand,f,support,params)

if isempty(cand.freq) || isempty(allCand.freq)
    return;
end

cand = sortCandidatesByFreq(cand);
allCand = sortCandidatesByFreq(allCand);
support = normCurve(support(:));
f = f(:);

while numel(cand.freq) < params.preferredMaxSignalK

    edges = [min(f), cand.freq(:).', max(f)];
    gaps = diff(edges);

    [gapVal,gapIdx] = max(gaps);

    if gapVal < params.rescueLargeGapHz
        break;
    end

    L = edges(gapIdx);
    R = edges(gapIdx+1);

    idxCandidate = allCand.freq > L+params.edgeRejectHz & allCand.freq < R-params.edgeRejectHz;

    if ~any(idxCandidate)
        break;
    end

    candidateIdx = find(idxCandidate);
    bestScore = -inf;
    bestIdx = NaN;

    for ii = candidateIdx(:).'
        [~,fi] = min(abs(f-allCand.freq(ii)));
        qScore = allCand.quality(ii);
        sScore = support(fi);
        score = 0.65*qScore + 0.35*sScore;

        if score > bestScore
            bestScore = score;
            bestIdx = ii;
        end
    end

    if isnan(bestIdx)
        break;
    end

    if bestScore < params.rescueMinSupportFrac
        break;
    end

    if any(abs(allCand.freq(bestIdx)-cand.freq) < params.minPeakDistanceHz)
        break;
    end

    cand.freq(end+1) = allCand.freq(bestIdx);
    cand.height(end+1) = allCand.height(bestIdx);
    cand.persistence(end+1) = allCand.persistence(bestIdx);
    cand.prominence(end+1) = allCand.prominence(bestIdx);
    cand.quality(end+1) = allCand.quality(bestIdx);

    cand = sortCandidatesByFreq(cand);
end
end

function cand = subsetCandidates(cand,idx)

idx = idx(:).';

cand.freq = cand.freq(idx);
cand.height = cand.height(idx);
cand.persistence = cand.persistence(idx);
cand.prominence = cand.prominence(idx);
cand.quality = cand.quality(idx);
end

function cand = sortCandidatesByFreq(cand)

if isempty(cand.freq)
    return;
end

[cand.freq,ord] = sort(cand.freq);
cand.height = cand.height(ord);
cand.persistence = cand.persistence(ord);
cand.prominence = cand.prominence(ord);
cand.quality = cand.quality(ord);
end

function peaks = evidenceClusterPeaks(f,score,K)

f = f(:);
score = normCurve(score(:));

K = max(1,round(K));
w = score.^2;
w(score < 0.05) = 0;
w = w(:);

if sum(w) <= eps || numel(f) < K
    lo = min(f);
    hi = max(f);

    if K == 1
        peaks = mean([lo hi]);
    else
        peaks = linspace(lo+0.10*(hi-lo),hi-0.10*(hi-lo),K);
    end

    peaks = sort(peaks(:).');
    return;
end

w = w./(sum(w)+eps);
probs = linspace(0.15,0.85,K);
centres = weightedQuantile(f,w,probs);
centres = sort(centres(:).');

for iter = 1:60

    D = abs(bsxfun(@minus,f(:),centres(:).'));
    [~,lab] = min(D,[],2);
    lab = lab(:);

    newC = centres;

    for k = 1:K
        id = lab == k;

        if any(id)
            fk = f(id);
            wk = w(id);

            fk = fk(:);
            wk = wk(:);

            sw = sum(wk);

            if sw > eps
                newC(k) = sum(fk.*wk)/sw;
            end
        end
    end

    newC = sort(newC(:).');

    if max(abs(newC-centres)) < 1e-4
        centres = newC;
        break;
    end

    centres = newC;
end

D = abs(bsxfun(@minus,f(:),centres(:).'));
[~,lab] = min(D,[],2);
lab = lab(:);

peaks = zeros(1,K);

for k = 1:K
    id = lab == k;

    if ~any(id)
        peaks(k) = centres(k);
    else
        ff = f(id);
        ss = score(id);
        ff = ff(:);
        ss = ss(:);
        [~,mx] = max(ss);
        peaks(k) = ff(mx);
    end
end

peaks = sort(peaks(:).');
end

function q = weightedQuantile(x,w,probs)

x = x(:);
w = w(:);
probs = probs(:).';

if isempty(x) || isempty(w) || sum(w) <= eps
    q = zeros(size(probs));
    return;
end

[x,ord] = sort(x);
w = w(ord);
w = w./(sum(w)+eps);

cw = cumsum(w);
q = zeros(size(probs));

for i = 1:numel(probs)
    idx = find(cw >= probs(i),1,'first');

    if isempty(idx)
        q(i) = x(end);
    else
        q(i) = x(idx);
    end
end

q = q(:).';
end

function boundaries = selectSVMB(freqHz,curve,pbar,kappa,stab,peaks,params)

peaks = sort(peaks(:).');

if numel(peaks) < 2
    boundaries = [0 params.residualCutoffHz params.fs/2];
    return;
end

idxBand = freqHz >= params.analysisBandHz(1) & freqHz <= params.analysisBandHz(2);

f = freqHz(idxBand);
q = normCurve(curve(idxBand));
p = normCurve(pbar(idxBand));
g = normCurve(kappa(idxBand));
s = normCurve(stab(idxBand));

interior = zeros(1,numel(peaks)-1);

for k = 1:numel(peaks)-1
    interior(k) = svmbBoundary(f,q,p,g,s,peaks(k),peaks(k+1),params);
end

interior = interior(interior > 0 & interior < params.residualCutoffHz);
boundaries = unique(sort([0 interior params.residualCutoffHz params.fs/2]));
end

function bhz = svmbBoundary(f,curve,pbar,kappa,stab,lp,rp,params)

f     = f(:);
curve = normCurve(curve(:));
pbar  = normCurve(pbar(:));
kappa = normCurve(kappa(:));
stab  = normCurve(stab(:));

L = lp + params.valleyGuardHz;
R = rp - params.valleyGuardHz;

if R <= L
    bhz = (lp+rp)/2;
    return;
end

idx = f >= L & f <= R;

if ~any(idx)
    bhz = (lp+rp)/2;
    return;
end

ff = f(idx);

V = 0.55*normCurve(curve(idx)) + ...
    0.20*normCurve(pbar(idx))  + ...
    0.15*normCurve(kappa(idx)) + ...
    0.10*normCurve(stab(idx));

V = normCurve(V(:));

thr = min(V) + params.valleyQuantile*(max(V)-min(V)+eps);
low = V <= thr;

if ~any(low)
    [~,ord] = sort(V,'ascend');
    low = false(size(V));
    nTake = max(3,round(params.lowValleyFallbackFrac*numel(ord)));
    nTake = min(nTake,numel(ord));
    low(ord(1:nTake)) = true;
end

fLow = ff(low);
vLow = V(low);

fLow = fLow(:);
vLow = vLow(:);

mid = (lp+rp)/2;
span = max(rp-lp,eps);

depthMass = max(vLow)-vLow+eps;
centerMass = exp(-params.centerBiasStrength*((fLow-mid)./(0.5*span)).^2);
balanceMass = 1./(1+params.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));

mass = depthMass.*centerMass.*balanceMass;
mass = mass(:);

if sum(mass) <= eps
    bhz = median(fLow);
else
    bhz = sum(fLow.*mass)/(sum(mass)+eps);
end

bhz = max(L,min(R,bhz));
end

function boundaries = selectSimpleMin(freqHz,curve,peaks,params)

peaks = sort(peaks(:).');

if numel(peaks) < 2
    boundaries = [0 params.residualCutoffHz params.fs/2];
    return;
end

idxBand = freqHz >= params.analysisBandHz(1) & freqHz <= params.analysisBandHz(2);

f = freqHz(idxBand);
q = normCurve(curve(idxBand));

interior = zeros(1,numel(peaks)-1);

for k = 1:numel(peaks)-1

    L = peaks(k) + params.valleyGuardHz;
    R = peaks(k+1) - params.valleyGuardHz;

    idx = f >= L & f <= R;

    if any(idx)
        ff = f(idx);
        qq = q(idx);
        [~,mi] = min(qq);
        interior(k) = ff(mi);
    else
        interior(k) = mean(peaks(k:k+1));
    end
end

boundaries = unique(sort([0 interior params.residualCutoffHz params.fs/2]));
end

function filters = buildTightFilters(boundaries,fs,N)

boundaries = sort(boundaries(:).');
K = numel(boundaries)-1;

freq = (0:N-1)*(fs/N);
fpos = freq;
fpos(freq > fs/2) = fs - freq(freq > fs/2);

U = zeros(K,N);

for k = 1:K

    low = boundaries(k);
    high = boundaries(k+1);

    H = double(fpos >= low & fpos <= high);
    trans = max(0.5,0.08*(high-low));

    idxL = fpos >= max(0,low-trans) & fpos < low;
    if any(idxL)
        xx = (fpos(idxL)-(low-trans))/trans;
        H(idxL) = 0.5 - 0.5*cos(pi*xx);
    end

    idxR = fpos > high & fpos <= min(fs/2,high+trans);
    if any(idxR)
        xx = (fpos(idxR)-high)/trans;
        H(idxR) = 0.5 + 0.5*cos(pi*xx);
    end

    U(k,:) = H;
end

filters = U./sqrt(sum(U.^2,1)+eps);
end

function Y = applyFilters(Xone,filters)

Xone = orientChannelsBySamples(Xone);

[M,N] = size(Xone);
K = size(filters,1);

Y = zeros(K,M,N);

for m = 1:M
    Xf = fft(Xone(m,:));

    for k = 1:K
        Y(k,m,:) = real(ifft(Xf.*filters(k,:)));
    end
end
end

function X = orientChannelsBySamples(X)

X = squeeze(X);

if size(X,1) > size(X,2)
    X = X.';
end
end

function Y = orientModes(Y)

Y = squeeze(Y);

if isempty(Y)
    return;
end

if ndims(Y) ~= 3
    error('Mode array must be mode x channel x sample.');
end
end

function centres = estimateModeCentres(Y,fs,params)

Y = orientModes(Y);

if isempty(Y)
    centres = [];
    return;
end

[K,M,N] = size(Y);

freq = (0:N-1)*(fs/N);
pos = freq <= fs/2;
f = freq(pos);

centres = zeros(1,K);

for k = 1:K
    P = zeros(1,numel(f));

    for m = 1:M
        y = squeeze(Y(k,m,:)).';
        Yf = fft(y);
        P = P + abs(Yf(pos)).^2;
    end

    band = f >= 0.5 & f <= params.residualCutoffHz;

    if any(band)
        fb = f(band);
        Pb = P(band);

        if sum(Pb) <= eps
            centres(k) = 0;
        else
            [~,mx] = max(Pb);
            centres(k) = fb(mx);
        end
    else
        centres(k) = 0;
    end
end

centres = centres(:).';
end

function boundaries = deriveBoundariesFromCentres(centres,params)

centres = sort(centres(:).');
centres = centres(centres >= params.analysisBandHz(1) & centres <= params.residualCutoffHz);

if isempty(centres)
    boundaries = [0 params.residualCutoffHz params.fs/2];
    return;
end

if numel(centres) == 1
    boundaries = [0 params.residualCutoffHz params.fs/2];
    return;
end

interior = 0.5*(centres(1:end-1)+centres(2:end));
boundaries = unique(sort([0 interior params.residualCutoffHz params.fs/2]));
end

function met = computeAllMetrics(data,out,params)

if ~out.Success || isempty(out.SignalModes)
    met = failedMetrics();
    return;
end

SignalModes = out.SignalModes;
AllModes = out.AllModes;

SignalModes = orientModes(SignalModes);
AllModes = orientModes(AllModes);

Xone = squeeze(data.X(1,:,:));
Xone = orientChannelsBySamples(Xone);

Xrec = squeeze(sum(AllModes,1));

if size(Xrec,1) ~= size(Xone,1)
    Xrec = Xrec.';
end

relErr = norm(Xone(:)-Xrec(:))/(norm(Xone(:))+eps);
recSNR = 20*log10((norm(Xone(:))+eps)/(norm(Xone(:)-Xrec(:))+eps));

trueInt = signalInteriorBoundaries(data.trueBoundariesHz,params);
estInt = signalInteriorBoundaries(out.BoundariesHz,params);

[bMean,bMed,bMax] = boundaryErrors(estInt,trueInt);

modeCentres = estimateModeCentres(SignalModes,params.fs,params);
assign = matchModesToTruth(data,SignalModes,modeCentres,params);

[JIA,JIF] = computeJIAJIF_modes(SignalModes,params.fs);

Ktrue = data.trueK;

corrVals = nan(1,Ktrue);
ifVals = nan(1,Ktrue);
jiaVals = nan(1,Ktrue);
leakVals = nan(1,Ktrue);
concVals = nan(1,Ktrue);

for kt = 1:Ktrue
    ke = assign.estForTrue(kt);

    if isnan(ke) || ke < 1 || ke > size(SignalModes,1)
        continue;
    end

    trueMode = squeeze(data.trueModes(:,kt,:,1));
    estMode = squeeze(SignalModes(ke,:,:));

    corrVals(kt) = abs(corrSafe(trueMode(:),estMode(:)));
    ifVals(kt) = sqrt(safeMean((movmean(JIF(ke,:),9) - data.trueIF(kt,:)).^2));

    jia = JIA(ke,:);
    jia = jia./(max(jia)+eps);
    jiaVals(kt) = sqrt(safeMean((jia - data.trueJIA(kt,:)).^2));

    leakVals(kt) = spectralLeakageSingle(squeeze(SignalModes(ke,:,:)),params.fs,data.centresHz(kt),params);
    concVals(kt) = 1 - leakVals(kt);
end

orthIdx = computeOrthogonalityIndex(SignalModes);
mixIdx = safeMean(1 - corrVals);
mixIdx = mixIdx + 0.25*safeMean(leakVals);
mixIdx = mixIdx + 0.10*orthIdx;

% Signal-only K mismatch penalty
mixIdx = mixIdx + 0.05*abs(size(SignalModes,1)-Ktrue);

met = struct();
met.BoundaryErr_meanHz = bMean;
met.BoundaryErr_medianHz = bMed;
met.BoundaryErr_maxHz = bMax;
met.MatchedModeCorr = safeMean(corrVals);
met.ModeRecoveryScore = safeMean(corrVals) - 0.05*abs(size(SignalModes,1)-Ktrue);
met.IF_RMSE_Hz = safeMean(ifVals);
met.JIA_Error = safeMean(jiaVals);
met.SpectralLeakage = safeMean(leakVals);
met.ModeMixingIndex = mixIdx;
met.OrthogonalityIndex = orthIdx;
met.EnergyConcentration = safeMean(concVals);
met.TrueModePreservation = max(0,1-mixIdx);
met.NuisanceIntoTrueModes = met.SpectralLeakage;
met.RecSNR_dB = recSNR;
met.RelativeReconstructionError = relErr;
end

function b = signalInteriorBoundaries(boundaries,params)

b = boundaries(:).';
tol = 1e-6;

b = b(b > tol);
b = b(abs(b-params.residualCutoffHz) > tol);
b = b(abs(b-params.fs/2) > tol);
b = b(b < params.residualCutoffHz - tol);
b = sort(b(:).');
end

function met = failedMetrics()

met = struct();
met.BoundaryErr_meanHz = NaN;
met.BoundaryErr_medianHz = NaN;
met.BoundaryErr_maxHz = NaN;
met.MatchedModeCorr = NaN;
met.ModeRecoveryScore = NaN;
met.IF_RMSE_Hz = NaN;
met.JIA_Error = NaN;
met.SpectralLeakage = NaN;
met.ModeMixingIndex = NaN;
met.OrthogonalityIndex = NaN;
met.EnergyConcentration = NaN;
met.TrueModePreservation = NaN;
met.NuisanceIntoTrueModes = NaN;
met.RecSNR_dB = NaN;
met.RelativeReconstructionError = NaN;
end

function [bMean,bMed,bMax] = boundaryErrors(estInt,trueInt)

estInt = estInt(:).';
trueInt = trueInt(:).';

if isempty(trueInt)
    bMean = NaN;
    bMed = NaN;
    bMax = NaN;
    return;
end

if isempty(estInt)
    e = 8*ones(size(trueInt));
else
    e = zeros(size(trueInt));

    for i = 1:numel(trueInt)
        e(i) = min(abs(estInt-trueInt(i)));
    end
end

extra = max(0,numel(estInt)-numel(trueInt));
missing = max(0,numel(trueInt)-numel(estInt));
penalty = 1.5*(extra+missing);

bMean = mean(e) + penalty;
bMed = median(e) + penalty;
bMax = max(e) + penalty;
end

function assign = matchModesToTruth(data,Y,modeCentres,params)

Y = orientModes(Y);

[Kest,~,~] = size(Y);
Ktrue = data.trueK;

if Kest == 0
    assign.estForTrue = nan(1,Ktrue);
    assign.cost = nan;
    return;
end

energy = modeEnergy(Y);
centres = modeCentres(:).';

candidate = find(centres >= params.analysisBandHz(1) & centres <= params.residualCutoffHz);

if isempty(candidate)
    candidate = 1:Kest;
end

if numel(candidate) > 8
    [~,ord] = sort(energy(candidate),'descend');
    candidate = candidate(ord(1:8));
end

Kcand = numel(candidate);
cost = zeros(Ktrue,Kcand);

for kt = 1:Ktrue
    trueMode = squeeze(data.trueModes(:,kt,:,1));

    for jj = 1:Kcand
        ke = candidate(jj);
        estMode = squeeze(Y(ke,:,:));

        c = abs(corrSafe(trueMode(:),estMode(:)));
        fd = min(abs(centres(ke)-data.centresHz(kt))/20,1);
        eo = min(energyOverlap(trueMode,estMode),1);

        cost(kt,jj) = 0.55*(1-c) + 0.35*fd + 0.10*(1-eo);
    end
end

if Kcand >= Ktrue
    [bestCols,bestCost] = bruteForceAssign(cost);
    estForTrue = nan(1,Ktrue);

    for kt = 1:Ktrue
        estForTrue(kt) = candidate(bestCols(kt));
    end

    assign.estForTrue = estForTrue;
    assign.cost = bestCost;
else
    estForTrue = nan(1,Ktrue);
    used = false(1,Kcand);

    for kt = 1:Ktrue
        [~,ord] = sort(cost(kt,:),'ascend');

        for j = 1:numel(ord)
            if ~used(ord(j))
                estForTrue(kt) = candidate(ord(j));
                used(ord(j)) = true;
                break;
            end
        end
    end

    assign.estForTrue = estForTrue;
    assign.cost = NaN;
end
end

function [bestCols,bestCost] = bruteForceAssign(cost)

[Ktrue,Kcand] = size(cost);

if Ktrue == 0 || Kcand == 0
    bestCols = [];
    bestCost = NaN;
    return;
end

comb = nchoosek(1:Kcand,Ktrue);

bestCost = inf;
bestCols = 1:Ktrue;

for i = 1:size(comb,1)
    P = perms(comb(i,:));

    for p = 1:size(P,1)
        c = 0;

        for kt = 1:Ktrue
            c = c + cost(kt,P(p,kt));
        end

        if c < bestCost
            bestCost = c;
            bestCols = P(p,:);
        end
    end
end
end

function e = modeEnergy(Y)

Y = orientModes(Y);
K = size(Y,1);
e = zeros(1,K);

for k = 1:K
    tmp = squeeze(Y(k,:,:));
    e(k) = sum(tmp(:).^2);
end
end

function ov = energyOverlap(a,b)

a = a(:);
b = b(:);

ea = sum(a.^2);
eb = sum(b.^2);

ov = min(ea,eb)/(max(ea,eb)+eps);
end

function [JIA,JIF] = computeJIAJIF_modes(Y,fs)

Y = orientModes(Y);

[K,M,N] = size(Y);

JIA = zeros(K,N);
JIF = zeros(K,N);
rho = ones(M,1)/M;

for k = 1:K

    amp = zeros(M,N);
    instF = zeros(M,N);

    for m = 1:M
        y = squeeze(Y(k,m,:)).';
        z = analyticSignalFFT(y);

        amp(m,:) = abs(z);

        ph = unwrap(angle(z));
        fi = [diff(ph), ph(end)-ph(end-1)]*fs/(2*pi);

        fi(fi < 0) = NaN;
        fi(fi > fs/2) = NaN;
        fi = fillNanLinear(fi);

        instF(m,:) = fi;
    end

    den = zeros(1,N);
    num = zeros(1,N);

    for m = 1:M
        w = rho(m)*amp(m,:).^2;
        den = den + w;
        num = num + w.*instF(m,:);
    end

    JIA(k,:) = sqrt(sum((rho(:).*amp.^2),1));
    JIF(k,:) = num./(den+eps);
end
end

function z = analyticSignalFFT(x)

x = x(:).';
N = numel(x);
X = fft(x);
h = zeros(1,N);

if mod(N,2) == 0
    h(1) = 1;
    h(N/2+1) = 1;
    h(2:N/2) = 2;
else
    h(1) = 1;
    h(2:(N+1)/2) = 2;
end

z = ifft(X.*h);
end

function x = fillNanLinear(x)

x = x(:).';
bad = isnan(x) | ~isfinite(x);

if ~any(bad)
    return;
end

good = ~bad;

if sum(good) < 2
    x(bad) = 0;
    return;
end

x(bad) = interp1(find(good),x(good),find(bad),'linear','extrap');
end

function leak = spectralLeakageSingle(Ycm,fs,centreHz,params)

Ycm = squeeze(Ycm);

if size(Ycm,1) > size(Ycm,2)
    if size(Ycm,2) < 20
        Ycm = Ycm.';
    end
end

[M,N] = size(Ycm);

freq = (0:N-1)*(fs/N);
pos = freq <= fs/2;
f = freq(pos);

P = zeros(1,numel(f));

for m = 1:M
    y = Ycm(m,:);
    Yf = fft(y);
    P = P + abs(Yf(pos)).^2;
end

bandGood = f >= max(params.analysisBandHz(1),centreHz-4) & ...
           f <= min(params.residualCutoffHz,centreHz+4);

bandAll = f >= params.analysisBandHz(1) & f <= params.residualCutoffHz;

if sum(P(bandAll)) <= eps
    leak = NaN;
else
    leak = 1 - sum(P(bandGood))/(sum(P(bandAll))+eps);
end
end

function leak = computeMeanSpectralLeakage(Y,centres,params)

Y = orientModes(Y);
K = size(Y,1);
vals = nan(1,K);

for k = 1:K
    vals(k) = spectralLeakageSingle(squeeze(Y(k,:,:)),params.fs,centres(k),params);
end

leak = safeMean(vals);
end

function oi = computeOrthogonalityIndex(Y)

Y = orientModes(Y);
K = size(Y,1);

if K < 2
    oi = 0;
    return;
end

vals = [];

for i = 1:K
    a = squeeze(Y(i,:,:));
    a = a(:);

    for j = i+1:K
        b = squeeze(Y(j,:,:));
        b = b(:);

        vals(end+1) = abs(dot(a,b))/(norm(a)*norm(b)+eps); %#ok<AGROW>
    end
end

oi = safeMean(vals);
end

function red = computeModeRedundancy(Y)

Y = orientModes(Y);
K = size(Y,1);

if K < 2
    red = 0;
    return;
end

vals = [];

for i = 1:K
    a = squeeze(Y(i,:,:));
    a = a(:);

    for j = i+1:K
        b = squeeze(Y(j,:,:));
        b = b(:);
        vals(end+1) = abs(corrSafe(a,b)); %#ok<AGROW>
    end
end

red = safeMean(vals);
end

function r = corrSafe(a,b)

a = a(:);
b = b(:);

if numel(a) ~= numel(b) || std(a) < eps || std(b) < eps
    r = 0;
    return;
end

C = corrcoef(a,b);
r = C(1,2);

if ~isfinite(r)
    r = 0;
end
end

function aggT = makeAggregatedTable(rawT)

methods = unique(rawT.Method,'stable');
exps = unique(rawT.ExpID,'stable');

ExpID = [];
Method = {};
N = [];
SuccessRate = [];
BoundaryErr_mean = [];
BoundaryErr_std = [];
MatchedModeCorr_mean = [];
ModeRecoveryScore_mean = [];
IF_RMSE_mean = [];
ModeMixingIndex_mean = [];
SpectralLeakage_mean = [];
OrthogonalityIndex_mean = [];
RecSNR_mean = [];
Runtime_mean = [];
EstimatedK_signal_mean = [];
EstimatedK_total_mean = [];
MeanSignalModes = [];
MeanTotalFilters = [];
MeanResidualModes = [];
KExact_signal_rate = [];

for e = 1:numel(exps)
    for m = 1:numel(methods)

        idx = rawT.ExpID == exps(e) & strcmp(rawT.Method,methods{m});

        ExpID(end+1,1) = exps(e); %#ok<AGROW>
        Method{end+1,1} = methods{m}; %#ok<AGROW>
        N(end+1,1) = sum(idx); %#ok<AGROW>
        SuccessRate(end+1,1) = safeMean(double(rawT.Success(idx))); %#ok<AGROW>
        BoundaryErr_mean(end+1,1) = safeMean(rawT.BoundaryErr_meanHz(idx)); %#ok<AGROW>
        BoundaryErr_std(end+1,1) = safeStd(rawT.BoundaryErr_meanHz(idx)); %#ok<AGROW>
        MatchedModeCorr_mean(end+1,1) = safeMean(rawT.MatchedModeCorr(idx)); %#ok<AGROW>
        ModeRecoveryScore_mean(end+1,1) = safeMean(rawT.ModeRecoveryScore(idx)); %#ok<AGROW>
        IF_RMSE_mean(end+1,1) = safeMean(rawT.IF_RMSE_Hz(idx)); %#ok<AGROW>
        ModeMixingIndex_mean(end+1,1) = safeMean(rawT.ModeMixingIndex(idx)); %#ok<AGROW>
        SpectralLeakage_mean(end+1,1) = safeMean(rawT.SpectralLeakage(idx)); %#ok<AGROW>
        OrthogonalityIndex_mean(end+1,1) = safeMean(rawT.OrthogonalityIndex(idx)); %#ok<AGROW>
        RecSNR_mean(end+1,1) = safeMean(rawT.RecSNR_dB(idx)); %#ok<AGROW>
        Runtime_mean(end+1,1) = safeMean(rawT.Runtime_sec(idx)); %#ok<AGROW>
        EstimatedK_signal_mean(end+1,1) = safeMean(rawT.EstimatedK_signal(idx)); %#ok<AGROW>
        EstimatedK_total_mean(end+1,1) = safeMean(rawT.EstimatedK_total(idx)); %#ok<AGROW>
        MeanSignalModes(end+1,1) = safeMean(rawT.NumSignalModes(idx)); %#ok<AGROW>
        MeanTotalFilters(end+1,1) = safeMean(rawT.NumFilters_total(idx)); %#ok<AGROW>
        MeanResidualModes(end+1,1) = safeMean(rawT.NumResidualModes(idx)); %#ok<AGROW>
        KExact_signal_rate(end+1,1) = safeMean(rawT.KExact_signal(idx)); %#ok<AGROW>
    end
end

aggT = table(ExpID,Method,N,SuccessRate,BoundaryErr_mean,BoundaryErr_std, ...
    MatchedModeCorr_mean,ModeRecoveryScore_mean,IF_RMSE_mean, ...
    ModeMixingIndex_mean,SpectralLeakage_mean,OrthogonalityIndex_mean, ...
    RecSNR_mean,Runtime_mean,EstimatedK_signal_mean,EstimatedK_total_mean, ...
    MeanSignalModes,MeanTotalFilters,MeanResidualModes,KExact_signal_rate);
end

function autoKT = makeAutoKTable(rawT)

methods = unique(rawT.Method,'stable');

Method = {};
N = [];
SuccessRate = [];
KExactRate_signal = [];
MeanKError_signal = [];
MedianEstimatedK_signal = [];
OverRate_signal = [];
UnderRate_signal = [];
FallbackRate = [];
MeanTotalFilters = [];
MeanResidualModes = [];

for m = 1:numel(methods)
    idx = strcmp(rawT.Method,methods{m});

    Method{end+1,1} = methods{m}; %#ok<AGROW>
    N(end+1,1) = sum(idx); %#ok<AGROW>
    SuccessRate(end+1,1) = safeMean(double(rawT.Success(idx))); %#ok<AGROW>
    KExactRate_signal(end+1,1) = safeMean(rawT.KExact_signal(idx)); %#ok<AGROW>
    MeanKError_signal(end+1,1) = safeMean(rawT.KError_signal(idx)); %#ok<AGROW>
    MedianEstimatedK_signal(end+1,1) = safeMedian(rawT.EstimatedK_signal(idx)); %#ok<AGROW>
    OverRate_signal(end+1,1) = safeMean(rawT.OverDecomposition_signal(idx) > 0); %#ok<AGROW>
    UnderRate_signal(end+1,1) = safeMean(rawT.UnderDecomposition_signal(idx) > 0); %#ok<AGROW>
    FallbackRate(end+1,1) = safeMean(rawT.FallbackUsed(idx)); %#ok<AGROW>
    MeanTotalFilters(end+1,1) = safeMean(rawT.NumFilters_total(idx)); %#ok<AGROW>
    MeanResidualModes(end+1,1) = safeMean(rawT.NumResidualModes(idx)); %#ok<AGROW>
end

autoKT = table(Method,N,SuccessRate,KExactRate_signal,MeanKError_signal, ...
    MedianEstimatedK_signal,OverRate_signal,UnderRate_signal,FallbackRate, ...
    MeanTotalFilters,MeanResidualModes);
end

function boundaryT = makeBoundaryTable(rawT)

methods = unique(rawT.Method,'stable');

Method = {};
N = [];
BoundaryErr_mean = [];
BoundaryErr_median = [];
BoundaryErr_max = [];
BoundaryErr_IQR = [];
NuisanceBoundaryErr_mean = [];

for m = 1:numel(methods)
    idx = strcmp(rawT.Method,methods{m});
    idxN = idx & ismember(rawT.ExpID,[6 7 8]);

    Method{end+1,1} = methods{m}; %#ok<AGROW>
    N(end+1,1) = sum(idx); %#ok<AGROW>
    BoundaryErr_mean(end+1,1) = safeMean(rawT.BoundaryErr_meanHz(idx)); %#ok<AGROW>
    BoundaryErr_median(end+1,1) = safeMedian(rawT.BoundaryErr_meanHz(idx)); %#ok<AGROW>
    BoundaryErr_max(end+1,1) = safeMax(rawT.BoundaryErr_maxHz(idx)); %#ok<AGROW>
    BoundaryErr_IQR(end+1,1) = safeIQR(rawT.BoundaryErr_meanHz(idx)); %#ok<AGROW>
    NuisanceBoundaryErr_mean(end+1,1) = safeMean(rawT.BoundaryErr_meanHz(idxN)); %#ok<AGROW>
end

boundaryT = table(Method,N,BoundaryErr_mean,BoundaryErr_median,BoundaryErr_max,BoundaryErr_IQR,NuisanceBoundaryErr_mean);
end

function modeMixingT = makeModeMixingTable(rawT)

methods = unique(rawT.Method,'stable');

Method = {};
N = [];
MatchedModeCorr_mean = [];
ModeRecoveryScore_mean = [];
IF_RMSE_mean = [];
JIA_Error_mean = [];
SpectralLeakage_mean = [];
ModeMixingIndex_mean = [];
OrthogonalityIndex_mean = [];
EnergyConcentration_mean = [];
TrueModePreservation_mean = [];
NuisanceIntoTrue_mean = [];

for m = 1:numel(methods)
    idx = strcmp(rawT.Method,methods{m});

    Method{end+1,1} = methods{m}; %#ok<AGROW>
    N(end+1,1) = sum(idx); %#ok<AGROW>
    MatchedModeCorr_mean(end+1,1) = safeMean(rawT.MatchedModeCorr(idx)); %#ok<AGROW>
    ModeRecoveryScore_mean(end+1,1) = safeMean(rawT.ModeRecoveryScore(idx)); %#ok<AGROW>
    IF_RMSE_mean(end+1,1) = safeMean(rawT.IF_RMSE_Hz(idx)); %#ok<AGROW>
    JIA_Error_mean(end+1,1) = safeMean(rawT.JIA_Error(idx)); %#ok<AGROW>
    SpectralLeakage_mean(end+1,1) = safeMean(rawT.SpectralLeakage(idx)); %#ok<AGROW>
    ModeMixingIndex_mean(end+1,1) = safeMean(rawT.ModeMixingIndex(idx)); %#ok<AGROW>
    OrthogonalityIndex_mean(end+1,1) = safeMean(rawT.OrthogonalityIndex(idx)); %#ok<AGROW>
    EnergyConcentration_mean(end+1,1) = safeMean(rawT.EnergyConcentration(idx)); %#ok<AGROW>
    TrueModePreservation_mean(end+1,1) = safeMean(rawT.TrueModePreservation(idx)); %#ok<AGROW>
    NuisanceIntoTrue_mean(end+1,1) = safeMean(rawT.NuisanceIntoTrueModes(idx)); %#ok<AGROW>
end

modeMixingT = table(Method,N,MatchedModeCorr_mean,ModeRecoveryScore_mean, ...
    IF_RMSE_mean,JIA_Error_mean,SpectralLeakage_mean,ModeMixingIndex_mean, ...
    OrthogonalityIndex_mean,EnergyConcentration_mean,TrueModePreservation_mean, ...
    NuisanceIntoTrue_mean);
end

function runtimeT = makeRuntimeTable(rawT)

methods = unique(rawT.Method,'stable');

Method = {};
Runtime_mean = [];
Runtime_median = [];
Runtime_std = [];

for m = 1:numel(methods)
    idx = strcmp(rawT.Method,methods{m});

    Method{end+1,1} = methods{m}; %#ok<AGROW>
    Runtime_mean(end+1,1) = safeMean(rawT.Runtime_sec(idx)); %#ok<AGROW>
    Runtime_median(end+1,1) = safeMedian(rawT.Runtime_sec(idx)); %#ok<AGROW>
    Runtime_std(end+1,1) = safeStd(rawT.Runtime_sec(idx)); %#ok<AGROW>
end

runtimeT = table(Method,Runtime_mean,Runtime_median,Runtime_std);
end

function statsT = makeStatisticsTable(rawT)

baselines = {'MEWT-like','MEMD-full','MVMD-autoK','MVMD-oracleK','MVMD-Ksweep-unsupervised'};
metrics = {'BoundaryErr_meanHz','IF_RMSE_Hz','ModeMixingIndex','SpectralLeakage','MatchedModeCorr','ModeRecoveryScore','Runtime_sec'};

ExperimentGroup = {};
Metric = {};
Baseline = {};
Npaired = [];
TS_mean = [];
Base_mean = [];
Diff_mean_TS_minus_Base = [];
Diff_median_TS_minus_Base = [];
CI95_low = [];
CI95_high = [];
Pvalue = [];
Effect_CliffsDelta = [];
BetterDirection = {};
TS_Better = [];

groups = {'All','Nuisance'};
groupExp = {1:8,[6 7 8]};

for gID = 1:numel(groups)

    exps = groupExp{gID};

    for mi = 1:numel(metrics)

        metric = metrics{mi};

        for b = 1:numel(baselines)

            baseName = baselines{b};

            [xTS,xBase] = pairedMetric(rawT,'TS-GC-EWD',baseName,metric,exps);

            if isempty(xTS)
                continue;
            end

            lowerBetter = isLowerBetter(metric);
            diff = xTS - xBase;

            p = pairedSignOrRankTest(xTS,xBase);
            [ciL,ciH] = bootstrapCIDiff(diff,500);
            cliff = cliffsDelta(xTS,xBase);

            if lowerBetter
                better = safeMean(xTS) < safeMean(xBase);
            else
                better = safeMean(xTS) > safeMean(xBase);
            end

            ExperimentGroup{end+1,1} = groups{gID}; %#ok<AGROW>
            Metric{end+1,1} = metric; %#ok<AGROW>
            Baseline{end+1,1} = baseName; %#ok<AGROW>
            Npaired(end+1,1) = numel(xTS); %#ok<AGROW>
            TS_mean(end+1,1) = safeMean(xTS); %#ok<AGROW>
            Base_mean(end+1,1) = safeMean(xBase); %#ok<AGROW>
            Diff_mean_TS_minus_Base(end+1,1) = safeMean(diff); %#ok<AGROW>
            Diff_median_TS_minus_Base(end+1,1) = safeMedian(diff); %#ok<AGROW>
            CI95_low(end+1,1) = ciL; %#ok<AGROW>
            CI95_high(end+1,1) = ciH; %#ok<AGROW>
            Pvalue(end+1,1) = p; %#ok<AGROW>
            Effect_CliffsDelta(end+1,1) = cliff; %#ok<AGROW>

            if lowerBetter
                BetterDirection{end+1,1} = 'lower-is-better'; %#ok<AGROW>
            else
                BetterDirection{end+1,1} = 'higher-is-better'; %#ok<AGROW>
            end

            TS_Better(end+1,1) = double(better); %#ok<AGROW>
        end
    end
end

statsT = table(ExperimentGroup,Metric,Baseline,Npaired,TS_mean,Base_mean, ...
    Diff_mean_TS_minus_Base,Diff_median_TS_minus_Base,CI95_low,CI95_high, ...
    Pvalue,Effect_CliffsDelta,BetterDirection,TS_Better);
end

function baselineComparisonT = makeBaselineComparisonTable(rawT)

baselines = {'MEWT-like','MEMD-full','MVMD-autoK','MVMD-oracleK','MVMD-Ksweep-unsupervised'};
metrics = {'BoundaryErr_meanHz','IF_RMSE_Hz','ModeMixingIndex','SpectralLeakage','MatchedModeCorr','ModeRecoveryScore','Runtime_sec'};

Baseline = {};
Group = {};
Metric = {};
TS_mean = [];
Base_mean = [];
Improvement_pct = [];
TS_Better = [];

for b = 1:numel(baselines)

    baseName = baselines{b};

    for groupID = 1:2

        if groupID == 1
            exps = 1:8;
            gname = 'All';
        else
            exps = [6 7 8];
            gname = 'Nuisance';
        end

        for mi = 1:numel(metrics)

            metric = metrics{mi};
            [xTS,xBase] = pairedMetric(rawT,'TS-GC-EWD',baseName,metric,exps);

            if isempty(xTS)
                continue;
            end

            lowerBetter = isLowerBetter(metric);
            tsM = safeMean(xTS);
            baseM = safeMean(xBase);

            if lowerBetter
                imp = 100*(baseM-tsM)/(abs(baseM)+eps);
                better = tsM < baseM;
            else
                imp = 100*(tsM-baseM)/(abs(baseM)+eps);
                better = tsM > baseM;
            end

            Baseline{end+1,1} = baseName; %#ok<AGROW>
            Group{end+1,1} = gname; %#ok<AGROW>
            Metric{end+1,1} = metric; %#ok<AGROW>
            TS_mean(end+1,1) = tsM; %#ok<AGROW>
            Base_mean(end+1,1) = baseM; %#ok<AGROW>
            Improvement_pct(end+1,1) = imp; %#ok<AGROW>
            TS_Better(end+1,1) = double(better); %#ok<AGROW>
        end
    end
end

baselineComparisonT = table(Baseline,Group,Metric,TS_mean,Base_mean,Improvement_pct,TS_Better);
end

function winLossT = makeWinLossTable(rawT)

baselines = {'MEWT-like','MEMD-full','MVMD-autoK','MVMD-oracleK','MVMD-Ksweep-unsupervised'};
metrics = {'BoundaryErr_meanHz','IF_RMSE_Hz','ModeMixingIndex','SpectralLeakage','MatchedModeCorr','ModeRecoveryScore','Runtime_sec'};

Baseline = {};
Group = {};
Wins = [];
Tests = [];
WinFraction = [];
Interpretation = {};

for b = 1:numel(baselines)

    baseName = baselines{b};

    for groupID = 1:2

        if groupID == 1
            exps = 1:8;
            gname = 'All';
        else
            exps = [6 7 8];
            gname = 'Nuisance';
        end

        wins = 0;
        tests = 0;

        for mi = 1:numel(metrics)

            metric = metrics{mi};
            [xTS,xBase] = pairedMetric(rawT,'TS-GC-EWD',baseName,metric,exps);

            if isempty(xTS)
                continue;
            end

            tests = tests + 1;

            if isLowerBetter(metric)
                wins = wins + double(safeMean(xTS) < safeMean(xBase));
            else
                wins = wins + double(safeMean(xTS) > safeMean(xBase));
            end
        end

        frac = wins/max(tests,1);

        Baseline{end+1,1} = baseName; %#ok<AGROW>
        Group{end+1,1} = gname; %#ok<AGROW>
        Wins(end+1,1) = wins; %#ok<AGROW>
        Tests(end+1,1) = tests; %#ok<AGROW>
        WinFraction(end+1,1) = frac; %#ok<AGROW>

        if frac >= 0.70
            Interpretation{end+1,1} = 'TS-GC-EWD better on majority of tested metrics'; %#ok<AGROW>
        elseif frac >= 0.45
            Interpretation{end+1,1} = 'mixed/partial advantage'; %#ok<AGROW>
        else
            Interpretation{end+1,1} = 'TS-GC-EWD not better overall'; %#ok<AGROW>
        end
    end
end

winLossT = table(Baseline,Group,Wins,Tests,WinFraction,Interpretation);
end

function claimT = makeClaimSupportTable(rawT,autoKT,boundaryT,modeMixingT,baselineComparisonT,statsT)

Claim = {};
Supported = {};
Evidence = {};
Limitation = {};

tsAuto = autoKT(strcmp(autoKT.Method,'TS-GC-EWD'),:);
tsBoundary = boundaryT(strcmp(boundaryT.Method,'TS-GC-EWD'),:);
tsMix = modeMixingT(strcmp(modeMixingT.Method,'TS-GC-EWD'),:);

kExact = getTableValue(tsAuto,'KExactRate_signal');
fallback = getTableValue(tsAuto,'FallbackRate');
nuisB = getTableValue(tsBoundary,'NuisanceBoundaryErr_mean');

Claim{end+1,1} = 'CS-PMD gives reliable automatic signal-mode discovery without oracle K.';
Supported{end+1,1} = supportLabel(kExact >= 0.90 && fallback <= 0.05);
Evidence{end+1,1} = sprintf('KExactRate_signal=%.3f; FallbackRate=%.3f; residual band excluded from signal K.',kExact,fallback);
Limitation{end+1,1} = 'Synthetic validation only; real EEG not tested here.';

mvmdAuto = autoKT(strcmp(autoKT.Method,'MVMD-autoK'),:);
mvmdAutoK = getTableValue(mvmdAuto,'KExactRate_signal');

Claim{end+1,1} = 'TS-GC-EWD has more automatic mode discovery than MVMD-autoK.';
if isnan(mvmdAutoK)
    Supported{end+1,1} = 'partial';
    Evidence{end+1,1} = 'MVMD-autoK unavailable or failed.';
else
    Supported{end+1,1} = supportLabel(kExact >= mvmdAutoK);
    Evidence{end+1,1} = sprintf('TS KExact_signal=%.3f; MVMD-autoK KExact_signal=%.3f; MVMD-oracleK uses true K.',kExact,mvmdAutoK);
end
Limitation{end+1,1} = 'MVMD-oracleK is an upper-bound reference, not a fully automatic method.';

Claim{end+1,1} = 'TS-GC-EWD gives adaptive shared-boundary detection.';
Supported{end+1,1} = supportLabel(nuisB < 4.0);
Evidence{end+1,1} = sprintf('Mean TS nuisance boundary error=%.3f Hz; boundaries learned by SVMB.',nuisB);
Limitation{end+1,1} = 'True boundaries are used for evaluation only.';

Claim{end+1,1} = 'TS-GC-EWD improves boundary placement over MEWT-like.';
Supported{end+1,1} = compareSupport(baselineComparisonT,'MEWT-like','Nuisance','BoundaryErr_meanHz');
Evidence{end+1,1} = comparisonEvidence(baselineComparisonT,'MEWT-like','Nuisance','BoundaryErr_meanHz');
Limitation{end+1,1} = 'Claim limited to synthetic experiments and computed metrics.';

Claim{end+1,1} = 'TS-GC-EWD improves boundary placement over MEMD-full.';
Supported{end+1,1} = compareSupport(baselineComparisonT,'MEMD-full','Nuisance','BoundaryErr_meanHz');
Evidence{end+1,1} = comparisonEvidence(baselineComparisonT,'MEMD-full','Nuisance','BoundaryErr_meanHz');
Limitation{end+1,1} = 'MEMD boundaries are derived from selected IMF centre frequencies.';

Claim{end+1,1} = 'TS-GC-EWD improves boundary placement over MVMD-autoK.';
Supported{end+1,1} = compareSupport(baselineComparisonT,'MVMD-autoK','Nuisance','BoundaryErr_meanHz');
Evidence{end+1,1} = comparisonEvidence(baselineComparisonT,'MVMD-autoK','Nuisance','BoundaryErr_meanHz');
Limitation{end+1,1} = 'MVMD-autoK boundaries are derived from mode centres, not native EWT boundaries.';

Claim{end+1,1} = 'TS-GC-EWD reduces mode mixing.';
supMix1 = compareSupport(baselineComparisonT,'MEWT-like','Nuisance','ModeMixingIndex');
supMix2 = compareSupport(baselineComparisonT,'MEMD-full','Nuisance','ModeMixingIndex');
supMix3 = compareSupport(baselineComparisonT,'MVMD-autoK','Nuisance','ModeMixingIndex');
Supported{end+1,1} = majoritySupport({supMix1,supMix2,supMix3});
Evidence{end+1,1} = sprintf('TS ModeMixingIndex mean=%.3f; check ModeMixing and Statistics sheets for paired tests.', ...
    getTableValue(tsMix,'ModeMixingIndex_mean'));
Limitation{end+1,1} = 'Supported only when mode-mixing metrics improve, not just boundary error.';

Claim{end+1,1} = 'TS-GC-EWD is better than full MEMD.';
Supported{end+1,1} = overallBaselineSupport(baselineComparisonT,'MEMD-full','Nuisance');
Evidence{end+1,1} = baselineWinEvidence(baselineComparisonT,'MEMD-full','Nuisance');
Limitation{end+1,1} = 'Only synthetic decomposition; MEMD native strengths may differ on other signals.';

Claim{end+1,1} = 'TS-GC-EWD is better than MVMD-autoK.';
Supported{end+1,1} = overallBaselineSupport(baselineComparisonT,'MVMD-autoK','Nuisance');
Evidence{end+1,1} = baselineWinEvidence(baselineComparisonT,'MVMD-autoK','Nuisance');
Limitation{end+1,1} = 'Does not imply superiority over MVMD-oracleK.';

Claim{end+1,1} = 'TS-GC-EWD is better than MVMD-oracleK.';
Supported{end+1,1} = overallBaselineSupport(baselineComparisonT,'MVMD-oracleK','Nuisance');
Evidence{end+1,1} = baselineWinEvidence(baselineComparisonT,'MVMD-oracleK','Nuisance');
Limitation{end+1,1} = 'MVMD-oracleK uses true K and is an upper-bound reference.';

Claim{end+1,1} = 'Clinical or real EEG classification superiority is established.';
Supported{end+1,1} = 'no';
Evidence{end+1,1} = 'This script performs synthetic decomposition validation only.';
Limitation{end+1,1} = 'Requires separate leakage-safe real EEG classification/clinical validation.';

claimT = table(Claim,Supported,Evidence,Limitation);
end

function [xTS,xBase] = pairedMetric(rawT,tsName,baseName,metric,exps)

xTS = [];
xBase = [];

seeds = unique(rawT.Seed);
expList = exps(:).';

for e = expList
    for s = seeds(:).'

        idxTS = rawT.Seed == s & rawT.ExpID == e & strcmp(rawT.Method,tsName);
        idxB = rawT.Seed == s & rawT.ExpID == e & strcmp(rawT.Method,baseName);

        if any(idxTS) && any(idxB)
            a = rawT.(metric)(find(idxTS,1,'first'));
            b = rawT.(metric)(find(idxB,1,'first'));

            if isfinite(a) && isfinite(b)
                xTS(end+1,1) = a; %#ok<AGROW>
                xBase(end+1,1) = b; %#ok<AGROW>
            end
        end
    end
end
end

function lower = isLowerBetter(metric)

higherBetter = {'MatchedModeCorr','ModeRecoveryScore','RecSNR_dB','EnergyConcentration','TrueModePreservation'};
lower = ~ismember(metric,higherBetter);
end

function p = pairedSignOrRankTest(x,y)

x = x(:);
y = y(:);
d = x - y;
d = d(isfinite(d) & d ~= 0);

if isempty(d)
    p = NaN;
    return;
end

if exist('signrank','file') == 2
    try
        p = signrank(x,y);
        return;
    catch
    end
end

n = numel(d);
k = min(sum(d > 0),sum(d < 0));

p = 2*binocdf_local(k,n,0.5);
p = min(1,p);
end

function p = binocdf_local(k,n,prob)

p = 0;

for i = 0:k
    p = p + nchoosek(n,i)*prob^i*(1-prob)^(n-i);
end
end

function [ciL,ciH] = bootstrapCIDiff(d,B)

d = d(:);
d = d(isfinite(d));

if isempty(d)
    ciL = NaN;
    ciH = NaN;
    return;
end

n = numel(d);
vals = zeros(B,1);

for b = 1:B
    idx = randi(n,n,1);
    vals(b) = mean(d(idx));
end

vals = sort(vals);
ciL = vals(max(1,round(0.025*B)));
ciH = vals(min(B,round(0.975*B)));
end

function cd = cliffsDelta(x,y)

x = x(:);
y = y(:);
x = x(isfinite(x));
y = y(isfinite(y));

if isempty(x) || isempty(y)
    cd = NaN;
    return;
end

gt = 0;
lt = 0;

for i = 1:numel(x)
    gt = gt + sum(x(i) > y);
    lt = lt + sum(x(i) < y);
end

cd = (gt-lt)/(numel(x)*numel(y));
end

function label = supportLabel(tf)

if tf
    label = 'yes';
else
    label = 'no';
end
end

function label = compareSupport(T,baseline,group,metric)

idx = strcmp(T.Baseline,baseline) & strcmp(T.Group,group) & strcmp(T.Metric,metric);

if ~any(idx)
    label = 'no';
    return;
end

imp = T.Improvement_pct(find(idx,1,'first'));

if ~isfinite(imp)
    label = 'no';
elseif imp > 10
    label = 'yes';
elseif imp > 0
    label = 'partial';
else
    label = 'no';
end
end

function txt = comparisonEvidence(T,baseline,group,metric)

idx = strcmp(T.Baseline,baseline) & strcmp(T.Group,group) & strcmp(T.Metric,metric);

if ~any(idx)
    txt = sprintf('%s %s %s comparison unavailable.',baseline,group,metric);
    return;
end

r = T(find(idx,1,'first'),:);
txt = sprintf('%s/%s/%s: TS mean=%.3f, baseline mean=%.3f, improvement=%.2f%%', ...
    baseline,group,metric,r.TS_mean,r.Base_mean,r.Improvement_pct);
end

function label = majoritySupport(labels)

yesCount = 0;
partialCount = 0;

for i = 1:numel(labels)
    if strcmp(labels{i},'yes')
        yesCount = yesCount + 1;
    elseif strcmp(labels{i},'partial')
        partialCount = partialCount + 1;
    end
end

if yesCount >= 2
    label = 'yes';
elseif yesCount + partialCount >= 2
    label = 'partial';
else
    label = 'no';
end
end

function label = overallBaselineSupport(T,baseline,group)

idx = strcmp(T.Baseline,baseline) & strcmp(T.Group,group);

if ~any(idx)
    label = 'no';
    return;
end

wins = sum(T.TS_Better(idx));
tests = sum(idx);

frac = wins/max(tests,1);

if frac >= 0.70
    label = 'yes';
elseif frac >= 0.45
    label = 'partial';
else
    label = 'no';
end
end

function txt = baselineWinEvidence(T,baseline,group)

idx = strcmp(T.Baseline,baseline) & strcmp(T.Group,group);

if ~any(idx)
    txt = sprintf('%s comparison unavailable.',baseline);
    return;
end

wins = sum(T.TS_Better(idx));
tests = sum(idx);

txt = sprintf('TS-GC-EWD wins %d/%d primary metric comparisons against %s in %s group.', ...
    wins,tests,baseline,group);
end

function v = getTableValue(T,varName)

if isempty(T) || ~ismember(varName,T.Properties.VariableNames)
    v = NaN;
else
    v = T.(varName)(1);
end
end

function fig = makeFigure1_decomposition(rep,params)

fig = [];

if ~isfield(rep,'data') || ~isfield(rep,'tsOut')
    return;
end

try
    fig = newSafeFigure(params,[2 2 24 18]);

    rows = 5;
    t = rep.data.t;
    Xone = squeeze(rep.data.X(1,:,:));

    subplot(rows,1,1);
    plot(t,Xone(1:min(4,size(Xone,1)),:)','LineWidth',0.8);
    title('A. Original representative multichannel signal');
    ylabel('Amplitude');
    grid on;

    subplot(rows,1,2);
    plotModeSummary(gca,rep.tsOut,'B. TS-GC-EWD signal modes only',t);

    subplot(rows,1,3);
    plotResidualSummary(gca,rep.tsOut,'C. TS-GC-EWD residual band',t);

    subplot(rows,1,4);
    if isfield(rep,'memdOut')
        plotModeSummary(gca,rep.memdOut,'D. MEMD selected signal IMFs',t);
    else
        title('D. MEMD unavailable');
    end

    subplot(rows,1,5);
    if isfield(rep,'mvmdAutoOut')
        plotModeSummary(gca,rep.mvmdAutoOut,'E. MVMD-autoK signal modes',t);
    else
        title('E. MVMD-autoK unavailable');
    end

    xlabel('Time (s)');

catch ME
    warning('Figure 1 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function plotModeSummary(ax,out,name,t)

axes(ax);
Y = out.SignalModes;
K = size(Y,1);
showK = min(K,5);

hold on;

for k = 1:showK
    y = squeeze(mean(Y(k,:,:),2));
    y = y(:).';
    y = y./(max(abs(y))+eps) + 2*(k-1);
    plot(t,y,'LineWidth',0.8);
end

title(sprintf('%s: Ksignal=%g, centres=%s',name,out.EstimatedK_signal,vec2str(out.CentreHz_signal,1)));
ylabel('Signal modes');
grid on;
end

function plotResidualSummary(ax,out,name,t)

axes(ax);

if isempty(out.ResidualModes) || size(out.ResidualModes,1) == 0
    title([name ': none']);
    return;
end

Y = out.ResidualModes;
y = squeeze(mean(Y(1,:,:),2));
y = y(:).';
y = y./(max(abs(y))+eps);
plot(t,y,'LineWidth',0.8);
title(sprintf('%s: residual modes=%g; excluded from signal K',name,out.NumResidualModes));
ylabel('Residual');
grid on;
end

function fig = makeFigure2_boundaries(rawT,rep,params)

fig = [];

try
    fig = newSafeFigure(params,[3 3 22 11]);

    if ~isfield(rep,'data')
        title('Representative boundary data unavailable');
        return;
    end

    methods = {'TS-GC-EWD','MEWT-like','MEMD-full','MVMD-autoK','MVMD-oracleK'};
    y = 1:numel(methods);

    hold on;

    trueInt = signalInteriorBoundaries(rep.data.trueBoundariesHz,params);

    for b = trueInt
        xline(b,'k:','LineWidth',1.5);
    end

    for m = 1:numel(methods)
        idx = rawT.Seed == 1 & rawT.ExpID == 8 & strcmp(rawT.Method,methods{m});

        if any(idx)
            btxt = rawT.BoundariesHz{find(idx,1,'first')};
            vals = parseVecString(btxt);
            vals = signalInteriorBoundaries(vals,params);

            for v = vals(:).'
                plot(v,y(m),'o','MarkerSize',8,'LineWidth',1.5);
            end
        end
    end

    set(gca,'YTick',y,'YTickLabel',methods,'YDir','reverse');
    xlabel('Signal boundary frequency (Hz)');
    title('Figure 2. Signal boundary comparison; residual boundary excluded');
    xlim([0 50]);
    grid on;

catch ME
    warning('Figure 2 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure3_autoK(autoKT,params)

fig = [];

try
    fig = newSafeFigure(params,[4 4 20 10]);

    vals = [autoKT.KExactRate_signal, autoKT.OverRate_signal, autoKT.UnderRate_signal, autoKT.FallbackRate];

    bar(vals);
    set(gca,'XTick',1:height(autoKT),'XTickLabel',autoKT.Method,'XTickLabelRotation',35);
    ylabel('Rate');
    ylim([0 1.05]);
    legend({'K exact signal','Over signal','Under signal','Fallback'}, ...
        'Location','northoutside','Orientation','horizontal');
    title('Figure 3. Signal K accuracy; residual EWT band excluded');
    grid on;

catch ME
    warning('Figure 3 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure4_boundary(boundaryT,params)

fig = [];

try
    fig = newSafeFigure(params,[5 5 20 10]);

    bar(boundaryT.BoundaryErr_mean);
    hold on;
    errorbar(1:height(boundaryT),boundaryT.BoundaryErr_mean,boundaryT.BoundaryErr_IQR/2,'k.','LineWidth',1.0);

    set(gca,'XTick',1:height(boundaryT),'XTickLabel',boundaryT.Method,'XTickLabelRotation',35);
    ylabel('Signal boundary error (Hz)');
    title('Figure 4. Boundary error; residual boundary excluded');
    grid on;

catch ME
    warning('Figure 4 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure5_mixing(modeMixingT,params)

fig = [];

try
    fig = newSafeFigure(params,[6 6 20 10]);

    vals = [modeMixingT.ModeMixingIndex_mean, modeMixingT.SpectralLeakage_mean, modeMixingT.OrthogonalityIndex_mean];

    bar(vals);
    set(gca,'XTick',1:height(modeMixingT),'XTickLabel',modeMixingT.Method,'XTickLabelRotation',35);
    ylabel('Index');
    legend({'Mode mixing','Spectral leakage','Orthogonality'}, ...
        'Location','northoutside','Orientation','horizontal');
    title('Figure 5. Signal-mode mixing metrics');
    grid on;

catch ME
    warning('Figure 5 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure6_ifRecovery(modeMixingT,params)

fig = [];

try
    fig = newSafeFigure(params,[7 7 20 10]);

    vals = [modeMixingT.IF_RMSE_mean, modeMixingT.ModeRecoveryScore_mean];

    bar(vals);
    set(gca,'XTick',1:height(modeMixingT),'XTickLabel',modeMixingT.Method,'XTickLabelRotation',35);
    legend({'IF RMSE','Mode recovery'},'Location','northoutside','Orientation','horizontal');
    title('Figure 6. IF error and mode recovery');
    grid on;

catch ME
    warning('Figure 6 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure7_runtime(runtimeT,params)

fig = [];

try
    fig = newSafeFigure(params,[8 8 20 10]);

    bar(runtimeT.Runtime_median);
    set(gca,'XTick',1:height(runtimeT),'XTickLabel',runtimeT.Method,'XTickLabelRotation',35);
    ylabel('Median runtime (s)');
    title('Figure 7. Runtime comparison');
    grid on;

catch ME
    warning('Figure 7 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = makeFigure8_nuisanceSummary(rawT,params)

fig = [];

try
    fig = newSafeFigure(params,[9 9 20 10]);

    methods = unique(rawT.Method,'stable');
    vals = zeros(numel(methods),3);

    for m = 1:numel(methods)
        idx = strcmp(rawT.Method,methods{m}) & ismember(rawT.ExpID,[6 7 8]);
        vals(m,1) = safeMean(rawT.BoundaryErr_meanHz(idx));
        vals(m,2) = safeMean(rawT.IF_RMSE_Hz(idx));
        vals(m,3) = safeMean(rawT.ModeMixingIndex(idx));
    end

    bar(vals);
    set(gca,'XTick',1:numel(methods),'XTickLabel',methods,'XTickLabelRotation',35);
    legend({'Boundary error','IF RMSE','Mode mixing'},'Location','northoutside','Orientation','horizontal');
    title('Figure 8. Nuisance experiments 6-8 summary');
    grid on;

catch ME
    warning('Figure 8 failed: %s',ME.message);
    if ~isempty(fig) && isgraphics(fig,'figure'); close(fig); end
    fig = [];
end
end

function fig = newSafeFigure(params,posCm)

if strcmpi(params.figureVisible,'on')
    fig = figure('Color','w','Units','centimeters','Position',posCm, ...
        'Toolbar','figure','MenuBar','figure','Visible','on');
else
    fig = figure('Color','w','Units','centimeters','Position',posCm, ...
        'Toolbar','none','MenuBar','none','Visible','off');
end

try
    set(fig,'Renderer','painters');
catch
end
end

function status = saveFigSafe(fig,pathNoExt,params)

status = struct();
status.PNG = false;
status.PDF = false;
status.FIG = false;
status.Message = '';

if nargin < 3
    params = struct();
end

if ~isfield(params,'saveEditableFig')
    params.saveEditableFig = false;
end

if isempty(fig) || ~isgraphics(fig,'figure')
    status.Message = 'invalid figure handle';
    return;
end

[folder,~,~] = fileparts(pathNoExt);

if ~exist(folder,'dir')
    mkdir(folder);
end

try
    set(fig,'Color','w');
catch
end

try
    set(fig,'Renderer','painters');
catch
end

try
    set(fig,'InvertHardcopy','off');
catch
end

try
    drawnow;
catch
end

pause(0.05);

pngFile = [pathNoExt '.png'];
pdfFile = [pathNoExt '.pdf'];
figFile = [pathNoExt '.fig'];

% Save PNG
try
    if exist('exportgraphics','file') == 2
        exportgraphics(fig,pngFile,'Resolution',600,'BackgroundColor','white');
    else
        print(fig,pngFile,'-dpng','-r600');
    end

    status.PNG = exist(pngFile,'file') == 2;
catch ME1
    try
        print(fig,pngFile,'-dpng','-r300');
        status.PNG = exist(pngFile,'file') == 2;
    catch ME2
        status.Message = appendMessage(status.Message,['PNG failed: ' ME1.message ' | fallback: ' ME2.message]);
    end
end

% Save PDF
try
    if exist('exportgraphics','file') == 2
        exportgraphics(fig,pdfFile,'ContentType','vector','BackgroundColor','white');
    else
        print(fig,pdfFile,'-dpdf','-painters');
    end

    status.PDF = exist(pdfFile,'file') == 2;
catch ME1
    try
        print(fig,pdfFile,'-dpdf','-painters');
        status.PDF = exist(pdfFile,'file') == 2;
    catch ME2
        status.Message = appendMessage(status.Message,['PDF failed: ' ME1.message ' | fallback: ' ME2.message]);
    end
end

% Save editable FIG only if explicitly enabled.
if params.saveEditableFig
    try
        savefig(fig,figFile,'compact');
        status.FIG = exist(figFile,'file') == 2;
    catch ME
        status.Message = appendMessage(status.Message,['FIG failed: ' ME.message]);
    end
else
    status.Message = appendMessage(status.Message,'FIG not saved automatically; saveEditableFig=false to avoid MATLAB graphics timeout');
end

if isempty(status.Message)
    status.Message = 'saved successfully';
end
end

function msg = appendMessage(msg,newText)

if isempty(msg)
    msg = newText;
else
    msg = [msg ' || ' newText];
end
end

function printStrictConclusion(claimT,baselineComparisonT,autoKT,boundaryT,modeMixingT)

for i = 1:height(claimT)
    fprintf('%s | Supported: %s\n',claimT.Claim{i},claimT.Supported{i});
    fprintf('  Evidence: %s\n',claimT.Evidence{i});
    fprintf('  Limitation: %s\n\n',claimT.Limitation{i});
end

fprintf('Plain-English interpretation:\n');

tsAuto = autoKT(strcmp(autoKT.Method,'TS-GC-EWD'),:);
if ~isempty(tsAuto)
    fprintf('- TS-GC-EWD automatic signal K exact rate: %.3f\n',tsAuto.KExactRate_signal);
    fprintf('- TS-GC-EWD mean signal K error: %.3f\n',tsAuto.MeanKError_signal);
    fprintf('- TS-GC-EWD mean total filters: %.3f\n',tsAuto.MeanTotalFilters);
    fprintf('- TS-GC-EWD mean residual modes: %.3f\n',tsAuto.MeanResidualModes);
end

tsB = boundaryT(strcmp(boundaryT.Method,'TS-GC-EWD'),:);
if ~isempty(tsB)
    fprintf('- TS-GC-EWD mean boundary error: %.3f Hz\n',tsB.BoundaryErr_mean);
    fprintf('- TS-GC-EWD nuisance boundary error: %.3f Hz\n',tsB.NuisanceBoundaryErr_mean);
end

tsM = modeMixingT(strcmp(modeMixingT.Method,'TS-GC-EWD'),:);
if ~isempty(tsM)
    fprintf('- TS-GC-EWD mode mixing index: %.3f\n',tsM.ModeMixingIndex_mean);
end

fprintf('\nDo not claim superiority over MEMD/MVMD unless ClaimSupport says yes.\n');
fprintf('MVMD-oracleK is an oracle upper-bound because it uses the true K.\n');
fprintf('Any real EEG or clinical claim requires a separate leakage-safe real-data study.\n');
fprintf('Residual EWT band is excluded from signal K and signal-mode metrics.\n');
end

function vals = parseVecString(s)

if isempty(s)
    vals = [];
    return;
end

s = strrep(s,'[','');
s = strrep(s,']','');
vals = sscanf(s,'%f').';
end

function y = normCurve(x)

x = x(:);

if isempty(x)
    y = x;
    return;
end

mn = min(x);
mx = max(x);

if abs(mx-mn) < eps
    y = zeros(size(x));
else
    y = (x-mn)./(mx-mn+eps);
end
end

function s = vec2str(v,nd)

if nargin < 2
    nd = 2;
end

v = v(:).';

if isempty(v)
    s = '[]';
    return;
end

fmt = ['%0.' num2str(nd) 'f '];
s = ['[' strtrim(sprintf(fmt,v)) ']'];
end

function m = safeMean(x)

x = x(:);
x = x(isfinite(x));

if isempty(x)
    m = NaN;
else
    m = mean(x);
end
end

function s = safeStd(x)

x = x(:);
x = x(isfinite(x));

if numel(x) < 2
    s = NaN;
else
    s = std(x);
end
end

function m = safeMedian(x)

x = x(:);
x = x(isfinite(x));

if isempty(x)
    m = NaN;
else
    m = median(x);
end
end

function q = safeIQR(x)

x = x(:);
x = x(isfinite(x));

if numel(x) < 2
    q = NaN;
    return;
end

x = sort(x);
q25 = percentileLocal(x,25);
q75 = percentileLocal(x,75);
q = q75 - q25;
end

function p = percentileLocal(x,prc)

x = sort(x(:));
n = numel(x);

if n == 0
    p = NaN;
    return;
end

pos = 1 + (prc/100)*(n-1);
lo = floor(pos);
hi = ceil(pos);

if lo == hi
    p = x(lo);
else
    p = x(lo) + (pos-lo)*(x(hi)-x(lo));
end
end

function m = safeMax(x)

x = x(:);
x = x(isfinite(x));

if isempty(x)
    m = NaN;
else
    m = max(x);
end
end
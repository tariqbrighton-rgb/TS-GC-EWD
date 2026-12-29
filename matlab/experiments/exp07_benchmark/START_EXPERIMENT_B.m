function START_EXPERIMENT_B(mode)
% One-command launch of the Royal Society Experiment B harmonised benchmark.
% Files and 94 participants remain separate from frozen Experiment A.
%
% START_EXPERIMENT_B('preflight') : verify all four data roots / tools
% START_EXPERIMENT_B('pilot')     : run first subject in EACH dataset, 1x5 CV
% START_EXPERIMENT_B('full')      : require pilots; run ALL 94 participants 10x5 CV
% START_EXPERIMENT_B('summary')   : consolidate four COMPLETE datasets
%
% Install/extract BioSig into Downloads\biosig-3.9.8-Windows-64bit first.
% MATLAB R2025a: needs Signal Processing + Statistics/ML toolboxes.
if nargin < 1 || isempty(mode)
    mode = 'pilot';
end
mode = lower(char(mode));
validModes = {'preflight','pilot','full','summary'};
assert(ismember(mode,validModes),'Invalid mode. Choose preflight, pilot, full, or summary.');
root = fileparts(mfilename('fullpath'));
addpath(root);
cfg = EXPERIMENT_B_CONFIG();
datasets = {'IVa','Chinese','IV2a','Netherlands'};

if strcmp(mode,'preflight')
    RUN_EXPERIMENT_B('preflight');
    return;
end
if strcmp(mode,'summary')
    SUMMARISE_EXPERIMENT_B();
    return;
end

% B runner's preflight and all participants use same config (no path hacks).
RUN_EXPERIMENT_B('preflight');
requiredFunctions = {'resample','butter','filtfilt','fitclinear','edfinfo','edfread'};
for i=1:numel(requiredFunctions)
    assert(~isempty(which(requiredFunctions{i})), ...
        'Missing MATLAB function/toolbox: %s',requiredFunctions{i});
end
if isempty(which('sload'))
    error(['BioSig sload is not on the MATLAB path. The runner tried auto-' ...
           'detection in Downloads\biosig-3.9.8-Windows-64bit. ' ...
           'Find sload.m in that folder or install BioSig, then rerun.']);
end

% Ensure ALL raw EEG/label directories exist before running anything.
for i=1:numel(datasets)
    ds=datasets{i}; p=cfg.paths.(ds);
    assert(isfolder(p),'Dataset directory missing for %s: %s',ds,p);
end
% Deeper completeness guard: runner preflight checks subject folder counts,
% and each loader asserts content/cue alignment before modelling.
assert(numel(dir(fullfile(cfg.paths.Chinese,'S*_MI_left_right_clean.mat')))==25, ...
       'Expected 25 Chinese clean subject files.');
for i=1:9
    s=sprintf('A%02d',i);
    assert(isfile(fullfile(cfg.paths.IV2a,[s 'T.gdf'])) && ...
           isfile(fullfile(cfg.paths.IV2a,[s 'E.gdf'])) && ...
           isfile(fullfile(cfg.paths.IV2aLabels,[s 'E.mat'])), ...
           'Missing BCI IV2a raw files/official evaluation labels for %s',s);
end
for i=1:55
    dirEEG=fullfile(cfg.paths.Netherlands,sprintf('sub-%d',i),'ses-0','eeg');
    assert(isfolder(dirEEG),'Netherlands missing folder: %s',dirEEG);
end
for s={'aa','al','av','aw','ay'}
    assert(isfile(fullfile(cfg.paths.IVa,['data_set_IVa_' s{1} '.mat'])), ...
           'Missing original IVa recording: %s',s{1});
end

if strcmp(mode,'full')
    for i=1:numel(datasets)
        ds=datasets{i}; pilot=fullfile(cfg.outputRoot,['B_' ds '_PILOT']);
        assert(isfile(fullfile(pilot,'ALL_SubjectSummary.csv')), ...
            'Pilot not completed for %s. Run START_EXPERIMENT_B(''pilot'') first.',ds);
    end
    fprintf(['\nIMPORTANT: This FULL run can take many hours. ' ...
        'All 94 participants, 10 repeats x 5 folds, 4 methods.\n']);
end

logdir=fullfile(cfg.outputRoot,'LOGS');
if ~isfolder(logdir),mkdir(logdir);end
logFile=fullfile(logdir,sprintf('%s_%s.log',upper(mode),datestr(now,'yyyymmdd_HHMMSS')));
diary(logFile);
cleanup=onCleanup(@()diary('off'));
fprintf('\nExperiment B started: %s | %s\n',mode,datestr(now,31));
fprintf('Output root: %s\n',cfg.outputRoot);
for i=1:numel(datasets)
    fprintf('\n===== %s (%d/%d) =====\n',datasets{i},i,numel(datasets));
    RUN_EXPERIMENT_B(mode,datasets{i});
end
fprintf('\nExperiment B %s COMPLETE. Log: %s\n',mode,logFile);
if strcmp(mode,'full')
    fprintf('Now run START_EXPERIMENT_B(''summary'') to produce participant-level tables.\n');
end
end

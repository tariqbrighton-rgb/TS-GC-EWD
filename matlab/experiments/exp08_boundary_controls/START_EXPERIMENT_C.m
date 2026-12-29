function START_EXPERIMENT_C(mode,dataset)
% Exact use: START_EXPERIMENT_C('pilot')
% Full dataset: START_EXPERIMENT_C('full','Chinese')
% Summary: START_EXPERIMENT_C('summary')
if nargin<1||isempty(mode),mode='preflight';end
if nargin<2||isempty(dataset),dataset='all';end
assert(any(strcmpi(mode,{'preflight','pilot','full','summary'})),'Invalid mode');
assert(any(strcmp(dataset,{'all','IVa','Chinese','IV2a','Netherlands'})),'Invalid dataset');
if strcmpi(mode,'summary')
    SUMMARISE_EXPERIMENT_C();return;
end
if strcmpi(mode,'full')
    assert(~strcmp(dataset,'all'), ...
        'Run one full dataset at a time after pilots: START_EXPERIMENT_C(''full'',''Chinese'')');
end
RUN_EXPERIMENT_C('preflight');
if strcmpi(mode,'preflight'),return;end
cfg=EXPERIMENT_C_CONFIG();
if ~isfolder(cfg.outputRoot),mkdir(cfg.outputRoot);end
logFolder=fullfile(cfg.outputRoot,'LOGS');if ~isfolder(logFolder),mkdir(logFolder);end
logPath=fullfile(logFolder,sprintf('%s_%s.log',upper(mode),datestr(now,'yyyymmdd_HHMMSS')));
diary(logPath); cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('\nExperiment C1 started: %s | %s\n',mode,datestr(now));
fprintf('Output root: %s\n',cfg.outputRoot);
if strcmpi(dataset,'all')
    datasets={'IVa','Chinese','IV2a','Netherlands'};
else
    datasets={dataset};
end
for i=1:numel(datasets)
    fprintf('\n===== %s (%d/%d) =====\n',datasets{i},i,numel(datasets));
    RUN_EXPERIMENT_C(mode,datasets{i});
end
fprintf('\nExperiment C1 %s COMPLETE. Log: %s\n',mode,logPath);
end

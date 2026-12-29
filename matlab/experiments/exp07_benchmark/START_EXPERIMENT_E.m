function START_EXPERIMENT_E(mode,dataset)
% Commands:
% START_EXPERIMENT_E('preflight')
% E_SELFTEST
% START_EXPERIMENT_E('pilot','IVa')
% E_SUMMARISE
% DO NOT RUN FULL BEFORE REVIEWING THE PILOT.
if nargin<1||isempty(mode),mode='preflight';end
if nargin<2||isempty(dataset)
    if strcmpi(mode,'pilot'),dataset='IVa';else,dataset='all';end
end
assert(any(strcmpi(mode,{'preflight','pilot','full'})),'Invalid mode');
assert(any(strcmp(dataset,{'all','IVa','Chinese','IV2a','Netherlands'})),'Invalid dataset');
if strcmpi(mode,'full'),assert(~strcmpi(dataset,'all'),'Run one dataset at a time');end
RUN_EXPERIMENT_E('preflight');
if strcmpi(mode,'preflight'),return;end
cfg=EXPERIMENT_E_CONFIG();
if ~isfolder(cfg.outputRoot),mkdir(cfg.outputRoot);end
logs=fullfile(cfg.outputRoot,'LOGS');if ~isfolder(logs),mkdir(logs);end
logfile=fullfile(logs,sprintf('%s_%s_%s.log',upper(mode),dataset,datestr(now,'yyyymmdd_HHMMSS')));
diary(logfile);c=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('\nExperiment E %s %s | %s\n',mode,dataset,datestr(now));
if strcmp(dataset,'all'),selected={'IVa','Chinese','IV2a','Netherlands'};else,selected={dataset};end
for i=1:numel(selected)
    RUN_EXPERIMENT_E(mode,selected{i});
end
fprintf('EXPERIMENT E %s COMPLETED. Log: %s\n',upper(mode),logfile);
end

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

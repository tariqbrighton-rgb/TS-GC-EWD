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

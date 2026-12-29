% Worked example in MATLAB: learn the partition, look at it and decode.
% Run from the repository folder:  run('examples/demo.m')
% The boundaries must agree with the Python example (examples/demo.py).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','matlab','core'));
d = load(fullfile(here,'demo_data.mat')); X = double(d.X); y = d.y(:); fs = d.fs;
cfg = EXPERIMENT_B_CONFIG();                       % settings of the main benchmark
cfg.candidateScaling = 'relative';                 % version 1.1 of the learner, as in the Python example
tr = (1:numel(y))' <= 100; te = ~tr;

% 1. learn the partition from training trials only; class labels are not used
model = learnTSGCEWDModel(X(tr,:,:), fs, cfg);
fprintf('modes K          : %d\n', model.Ksignal);
fprintf('centres (Hz)     : %s\n', num2str(model.peakAnchorsHz,'%.2f  '));
fprintf('boundaries (Hz)  : %s  (the last band is the residual)\n', num2str(model.boundariesHz,'%.2f  '));
fprintf('fallback used    : %d  (%s)\n', model.fallbackUsed, model.boundarySource);

% 2. decode with the partition fixed
Mtr = applyTSGCEWDFilterBank(X(tr,:,:), fs, model.boundariesHz);
Mte = applyTSGCEWDFilterBank(X(te,:,:), fs, model.boundariesHz);
[Ftr,Fte] = trainExtractModeCSP(Mtr, y(tr), Mte, model, cfg);
yhat = trainPredictLogisticTrainOnly(Ftr, y(tr), Fte, cfg);
fprintf('balanced accuracy: %.1f %% on %d test trials\n', 100*balancedAccuracy(y(te),yhat), sum(te));
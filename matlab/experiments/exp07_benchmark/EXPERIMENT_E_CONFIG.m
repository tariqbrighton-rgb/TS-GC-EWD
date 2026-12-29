function cfg=EXPERIMENT_E_CONFIG()
% Experiment E: new real-EEG multivariate comparison; preserves A/B/C1/D.
% The inherited B parameters, loaders and CV are frozen and unchanged.
cfg=EXPERIMENT_B_CONFIG();
home=getenv('USERPROFILE');if isempty(home),home=pwd;end
cfg.outputRoot=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_E_MULTIVARIATE_REAL_EEG_V1');
cfg.EfixedK=2;
cfg.EmemdDirections=64;
cfg.EmvmdAlpha=2000;
cfg.EmvmdTau=0;
cfg.EmvmdDC=0;
cfg.EmvmdInit=1;
cfg.EmvmdTol=1e-7;
cfg.EpeakSeparationHz=4;
cfg.EQuestion='Fixed K2, 8 raw CSP features, identical 10x5 folds/classifier';
cfg.EMEWTDisclosure=['Training-fold shared mean-amplitude EWT, scale-smoothed ' ...
    'power peak/valley detection: harmonised MEWT variant, not full 2019 pipeline'];
root=fileparts(mfilename('fullpath'));
third=fullfile(root,'THIRD_PARTY');
assert(isfile(fullfile(third,'memd.m')) && isfile(fullfile(third,'MVMD_new.m')), ...
    'Missing archived authentic third-party code in THIRD_PARTY');
addpath(third); % targeted only; never addpath(genpath(BioSig)).
end

function cfg=EXPERIMENT_C_CONFIG()
% Experiment C1: matched-K spectral boundary control. Does not modify A or B.
% Inherit EXACT preprocessing, loaders, ridge classifier and TS-GC-EWD
% hyperparameters from the proven B runner.
cfg=EXPERIMENT_B_CONFIG();
home=getenv('USERPROFILE'); if isempty(home),home=pwd;end
cfg.outputRoot=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_C1_BOUNDARY_CONTROLS');
cfg.C1Purpose='Training-only spectral boundary effects at inherited matched K';
cfg.C1Methods={'TSGCEWD_AutoK','EWD_UniformSameK','EWD_PSDQuantileSameK',...
    'FBCSP_EqualWidthSameK','FBCSP_9bands_MatchedFeatures',...
    'FBCSP_9bands','CSP_8_30','TSGCEWD_FixedK2'};
cfg.C1SharedKDisclosure=['Uniform, PSD-only and K-matched FBCSP controls inherit ' ...
    'the TRAINING-fold K from TS AutoK. Not independent AutoK methods.'];
end

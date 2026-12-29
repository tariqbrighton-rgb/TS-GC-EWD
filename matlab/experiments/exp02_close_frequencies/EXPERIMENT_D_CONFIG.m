function cfg=EXPERIMENT_D_CONFIG(mode)
% Separate synthetic mechanism experiment. Original B/C configs and results are unchanged.
if nargin<1,mode='pilot';end
assert(ismember(lower(string(mode)),["preflight","pilot","full","summary"]),'Invalid D mode');
cfg=EXPERIMENT_B_CONFIG(); % exact, frozen signal-learner settings from C1
home=getenv('USERPROFILE');if isempty(home),home=pwd;end
cfg.outputRoot=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_D_SPECTRAL_MECHANISM_V1');
cfg.D=struct();
cfg.D.name='D1_C1_frozen_engine_100Hz_3s_simulation';
cfg.D.fs=cfg.fs;
cfg.D.nChannels=numel(cfg.commonChannels);
cfg.D.nSamples=round(diff(cfg.epochSec)*cfg.fs);
cfg.D.scenarios={'S1_Separated','S2_Shifted','S3_Close','S4_CoherentWeakVsIncoherentNuisance', ...
  'S5_LowSNR','S6_TrialUnstableInterference','S7_Null_NoOscillations'};
cfg.D.methods={'TSGCEWD_AutoK','EWD_UniformSameK','EWD_PSDQuantileSameK', ...
  'EWD_PowerValleySameAnchors','TSGCEWD_OracleK_Diagnostic','EWD_OracleMidpoint_Diagnostic'};
cfg.D.version=1;
cfg.D.baseSeed=271828;
if strcmpi(mode,'pilot')
    cfg.D.seedNumbers=1:2;
    cfg.D.numTrain=36;cfg.D.numTest=18;
else
    cfg.D.seedNumbers=1:20;
    cfg.D.numTrain=72;cfg.D.numTest=36;
end
cfg.D.generator='D_SYNTHETIC_GENERATOR';
cfg.D.oracleDisclosure='Ground truth used only by two explicitly DIAGNOSTIC comparators and for held-out scoring; not claimable methods.';
cfg.D.boundaryReferenceDisclosure=['Frequency midpoints are pre-specified nominal reference positions, ' ...
  'not uniquely ground-truth optimal spectral boundaries.'];
cfg.D.timingDisclosure='TS learning time shared by same-K controls. Apply-only times do not establish end-to-end superiority.';
end

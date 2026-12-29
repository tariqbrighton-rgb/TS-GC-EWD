function cfg=EXPERIMENT_B_CONFIG()
% EXPERIMENT B (NEW): Do not modify or rerun the frozen Experiment A results.
% Edit only dataset paths as necessary. No original EEG raw files are in this ZIP.
cfg=struct();
home=getenv('USERPROFILE'); if isempty(home),home=pwd;end
dataRoot=getenv('TSGCEWD_DATA'); if isempty(dataRoot),dataRoot=fullfile(home,'Downloads');end
% IVa: use the actual folder holding the five original EEG MAT files.
% Check the previously used audit folder first, then a simple IVa_Data folder.
candidateIVa=fullfile(dataRoot,'IVa_FILTER_SCOPE_PAIRED_MATLAB_AUDIT_READY_20261011');
if isfile(fullfile(candidateIVa,'data_set_IVa_aa.mat'))
    cfg.paths.IVa=candidateIVa;
else
    cfg.paths.IVa=fullfile(dataRoot,'IVa_Data');
end
cfg.paths.Chinese=fullfile(dataRoot,'Chinese_Data');
% BCI IV-2a original GDF recordings and official evaluation labels.
cfg.paths.IV2a=fullfile(dataRoot,'IV2a_Data','EEG_BCI_IV_2a');
cfg.paths.IV2aLabels=fullfile(dataRoot,'IV2a_Data','true_labels');
cfg.paths.Netherlands=fullfile(dataRoot,'Netherlands_Data');
cfg.paths.BioSig=fullfile(dataRoot,'biosig-3.9.8-Windows-64bit');
cfg.outputRoot=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_B_HARMONISED');
cfg.commonChannels={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
% Seven-electrode intersection based on archived montage definitions; MUST validate
% against actual file headers and each subject in the pilot before full run.
cfg.fs=100;
cfg.epochSec=[0.5 3.5];
cfg.bandHz=[4 40];
cfg.standardCSPBandHz=[8 30];
cfg.fbcspBandsHz=[(4:4:36)' (8:4:40)'];
cfg.cspPairs=2; cfg.cspReg=1e-3;
cfg.useFeatureSelection=true; cfg.maxSelectedFeatures=50;
cfg.ridgeLambda=1e-3; % fixed a priori across four datasets
cfg.numRepeats=10;cfg.numFolds=5;cfg.rngSeed=42;
cfg.evidenceBandHz=[4 40]; cfg.residualCutoffHz=40;
cfg.profileName='Loose';cfg.K_signal_range=2:10;
cfg.minSignalModes=2;cfg.maxSignalModes=10;
cfg.transitionHz=1.50;cfg.alphaPower=0.65;cfg.betaCoherence=2.50;
cfg.gammaStability=1.50;cfg.consensusFloor=0.05;cfg.consensusSmoothBins=3;
cfg.peakMinDistanceHz=1.50;cfg.peakAbsThreshold=0.03;
cfg.peakRelativeThreshold=0.05;cfg.peakLocalPromFrac=0.010;
cfg.modelPenalty=0.04;cfg.persistenceScales=[1 2 3 4 5 6];
cfg.persistenceMatchHz=2.00;cfg.persistenceMin=0.20;
cfg.peakQualityMinFrac=0.05;cfg.peakEnergyCoverage=0.98;
cfg.mergeMinModeWidthHz=1.50;cfg.mergeWeakPeakRatio=0.18;
cfg.mergeShallowValleyFrac=0.04;cfg.valleyGuardHz=0.75;
cfg.candidateScaling='minmax'; % version 1.0 of the learner, as in the article; 'relative' is version 1.1
cfg.valleyQuantile=0.30;cfg.centerBiasStrength=1.20;
cfg.balancePenaltyStrength=0.35;cfg.lowValleyFallbackFrac=0.35;
% Dataset-specific original-loading guards.
cfg.fsExpected=250; cfg.nEEG=22;
cfg.epochStartSec=cfg.epochSec(1); cfg.epochEndSec=cfg.epochSec(2);
cfg.removeEpochMean=false; % shared demeaning occurs AFTER resampling in main
cfg.warnIfQCdropFractionExceeds=0.10;
cfg.warnIfNonfiniteDropFractionExceeds=0.10;
cfg.requireEachRun40Trials=true;
% Official IV2a 22-channel recorded order; check actual header if provided.
cfg.iv2aChannels={'Fz','FC3','FC1','FCz','FC2','FC4','C5','C3','C1','Cz','C2','C4','C6','CP3','CP1','CPz','CP2','CP4','P1','Pz','P2','POz'};
cfg.netherlandsChannels={'F3','Fz','F4','FC5','FC1','FC2','FC6','T7','C3','C4','Cz','T8','CP5','CP1','CP2','CP6'};
[tf,cfg.commonIndexIV2a]=ismember(cfg.commonChannels,cfg.iv2aChannels); assert(all(tf),'Missing shared IV2a labels');
[tf,cfg.commonIndexNL]=ismember(cfg.commonChannels,cfg.netherlandsChannels);assert(all(tf),'Missing shared Netherlands labels');
end

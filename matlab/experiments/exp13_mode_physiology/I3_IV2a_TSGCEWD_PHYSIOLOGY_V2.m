function I3_IV2a_TSGCEWD_PHYSIOLOGY_V2(mode)
% EXPERIMENT I3: genuine TS-GC-EWD MODE-SPECIFIC PRE-CUE PHYSIOLOGY.
% Royal Society--NSFC TS-GC-EWD; 2026-10-14.
% USAGE: I3_IV2a_TSGCEWD_PHYSIOLOGY_V2('preflight')
%        I3_IV2a_TSGCEWD_PHYSIOLOGY_V2('pilot')       % A01T only
%        I3_IV2a_TSGCEWD_PHYSIOLOGY_V2('full')        % fresh A01T--A09T
%
%        I3_IV2a_TSGCEWD_PHYSIOLOGY_V2('resume')      % reuse V1 A01-A07
%
% V2 fixes an over-strict I1/I3 trial identity assertion: I3 may exclude
% a valid I1 trial ONLY if its extra +3.0..+3.5s portion is not finite.
% Every I1-valid sample and trial identity is still verified exactly.
% The excluded I1 trial(s) are documented, never imputed.
%
% THIS IS AN EXPLORATORY, FOLD-OUT PHYSIOLOGICAL CONTROL, NOT EXPERIMENT H
% REPLAY: Experiment H pooled T and E sessions, while this uses T ONLY.
% No independent-session or cross-dataset transfer is implied.
%
% Important method facts:
% (a) The ORIGINAL learnTSGCEWDModel, CS-PMD, SVMB, and EWD filter bank
%     functions from RUN_EXPERIMENT_H.m are copied verbatim below.
% (b) The adaptive boundary is fitted exclusively on a training subset's
%     post-cue EEG [0.5,3.5) s, fs=100 Hz, 4-40 Hz; K_signal fixed at 2,
%     identically to H. All policies share the same participant/5-fold split.
% (c) The learned boundary is FROZEN when applied to held-out full epochs
%     [-1.5,3.5) s. Raw-mode-reference and mode filtering on the full
%     pre/post-cue epoch are matched across boundary policies.
% (d) The original 250-Hz I1/I2 accepted trials and cue IDs are verified,
%     but physiological absolute ERD values need not numerically match I1,
%     because this new paired comparison uses H's 100-Hz 4-40-Hz preprocessing.
% (e) The EWD FFT masks are applied to entire finite epochs; this can cause
%     temporal smearing into a pre-cue reference. We therefore report this
%     as an EXPLORATORY mode-physiology correspondence, not definitive
%     neuronal validation. Frequency support/very low mode power must be
%     considered before interpreting mode-level dB changes.
% (f) This script never refits a mode boundary on a test trial, but test
%     epochs are deterministically transformed using fixed FFT filters.
%
% Requires MATLAB R2025a; Signal Processing Toolbox; BioSig; original GDF;
% original I1 saved MAT trial identities; EXPERIMENT_B_CONFIG on path.

if nargin<1 || isempty(mode),mode='preflight';end
mode=lower(string(mode));
assert(isscalar(mode) && any(mode==["preflight","pilot","full","resume"]), ...
    'Choose preflight, pilot, resume, or full.');
assert(exist('EXPERIMENT_B_CONFIG','file')==2, ...
    'Add the existing Experiment H MATLAB pipeline folder to path first.');
assert(exist('sopen','file')==2 && exist('sread','file')==2, ...
    'BioSig sopen/sread missing. Reuse your existing BioSig MATLAB path.');
assert(exist('resample','file')==2 && exist('butter','file')==2 && ...
    exist('filtfilt','file')==2, ...
    'Signal Processing Toolbox resample/butter/filtfilt is required.');

cfg=EXPERIMENT_B_CONFIG();
cfg.K_signal_range=2; % as fixedCfg in H_evaluateSubject
assert(cfg.fs==100 && cfg.fsExpected==250 && ...
    isequal(cfg.bandHz,[4 40]) && cfg.residualCutoffHz==40 && ...
    isequal(cfg.epochSec,[0.5 3.5]), ...
    'Original frozen H/B configuration does not match expected setup.');
assert(isequal(cfg.commonIndexIV2a,[3 5 8 10 12 15 17]), ...
    'Unexpected official seven-electrode IV2a indexing.');

home=getenv('USERPROFILE');
assert(~isempty(home),'Expected Windows MATLAB USERPROFILE.');
base=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
    'IV2a_ALL9_TRAINING_20261014');
assert(isfolder(base),'Missing nine-subject verified I1 MAT folder:\n%s',base);
assert(isfolder(cfg.paths.IV2a),'Missing original GDF recording folder.');
if mode=="preflight"
    fprintf('\n===== I3 PREFLIGHT =====\n');
    for sid=1:9
        ss=sprintf('A%02d',sid);
        assert(isfile(fullfile(cfg.paths.IV2a,[ss 'T.gdf'])), ...
            'Missing GDF: %s',ss);
        assert(isfile(fullfile(base,ss,[ss 'T_LEFT_RIGHT_PRE_CUE.mat'])), ...
            'Missing saved I1 MAT: %s',ss);
    end
    fprintf('PASS: 9 original training GDF and 9 verified I1 MAT files.\n');
    fprintf('TS-GC-EWD: original H CS-PMD/SVMB + tight filters, K=2, fs=100.\n');
    fprintf('Next: I3_IV2a_TSGCEWD_PHYSIOLOGY_V2(''resume'')\n');
    return
end
if mode=="pilot"
    sids=1;
    out=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
        'I3_TSGCEWD_MODE_PHYSIOLOGY_V2','PILOT_A01');
elseif mode=="resume"
    % Existing V1 complete subject files are kept intact and reused.
    sids=1:9;
    out=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
        'I3_TSGCEWD_MODE_PHYSIOLOGY_V1','FULL_ALL9');
else
    sids=1:9;
    % A fresh run is segregated to avoid touching completed V1 output.
    out=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
        'I3_TSGCEWD_MODE_PHYSIOLOGY_V2','FULL_ALL9');
end
if ~isfolder(out),mkdir(out);end
assert(cfg.numFolds==5,'Frozen H folds must equal 5.');

labels=["FC1","FC2","C3","Cz","C4","CP1","CP2"];
conds=["Adaptive","Fixed13","Fixed18"];
modeNames=["Original","Mode1","Mode2","Residual"];
bandNames=["mu_8_13","beta_13_30"];
bandHz=[8 13;13 30];
baseWindow=[-0.75,-0.25];taskWindow=[0.5,2.5];
allTrial=table();allSensor=table();allBoundary=table();allQC=table();
% In resume mode, validate each cached completed subject against the
% VERIFIED I1 saved identities and the original I3 5-fold design.
if mode=="resume"
    assert(isfolder(out),'Missing original I3 V1 output folder.');
    assert(isfile(fullfile(out,'I3_QC.csv')), ...
        'Missing original I3 partial QC; cannot safely trust cached data.');
    oldRootQC=readtable(fullfile(out,'I3_QC.csv'),'TextType','string');
    cachedSubjects=strings(0,1);
    for jj=1:9
        ss=sprintf('A%02d',jj);
        sd=fullfile(out,ss);
        tf=fullfile(sd,[ss '_I3_TRIAL_MODE_PHYSIOLOGY.csv']);
        sf=fullfile(sd,[ss '_I3_FOLD_SENSOR_SUMMARY.csv']);
        bf=fullfile(sd,[ss '_I3_BOUNDARY_FITS.csv']);
        cf=fullfile(sd,[ss '_I3_CONFIG.mat']);
        filesPresent=[isfile(tf) isfile(sf) isfile(bf) isfile(cf)];
        assert(all(filesPresent) || ~any(filesPresent), ...
            'Incomplete cached I3 subject files for %s: STOP.',ss);
        if ~all(filesPresent),continue;end
        [Tc,Sc,Bc,Qc]=I3_loadVerifiedCache(sd,ss,base,oldRootQC);
        allTrial=[allTrial;Tc]; %#ok<AGROW>
        allSensor=[allSensor;Sc]; %#ok<AGROW>
        allBoundary=[allBoundary;Bc]; %#ok<AGROW>
        allQC=[allQC;Qc]; %#ok<AGROW>
        cachedSubjects(end+1,1)=string(ss); %#ok<AGROW>
        fprintf('Verified existing %s: %d trial rows, %d sensor-fold rows.\n', ...
            ss,height(Tc),height(Sc));
    end
    fprintf('I3 RESUME: %d cached subjects passed identity/count audits.\n', ...
        numel(cachedSubjects));
    nineIDs="A"+compose('%02d',1:9);
    sids=find(~ismember(nineIDs,cachedSubjects));
    fprintf('Remaining subjects: %s\n',strjoin(nineIDs(sids),' '));
end
for ii=1:numel(sids)
    sid=sids(ii);subj=sprintf('A%02d',sid);
    fprintf('\n========== I3 %s (%d/9) ==========\n',subj,sid);
    pathGDF=fullfile(cfg.paths.IV2a,[subj 'T.gdf']);
    pathMAT=fullfile(base,subj,[subj 'T_LEFT_RIGHT_PRE_CUE.mat']);
    [Xraw,y,trialIDs,fs,checkMax,excludedIDs]=I3_readAndVerify(pathGDF,pathMAT,cfg);
    if ~isempty(excludedIDs)
        fprintf('QC: %s has %d additional I3 epoch-only exclusion(s), IDs: %s\n', ...
            subj,numel(excludedIDs),strjoin(string(excludedIDs),','));
    end
    n=size(Xraw,1);
    fprintf('Accepted=%d left=%d right=%d; max I1 EEG replay diff=%.3g\n', ...
        n,sum(y==1),sum(y==2),checkMax);
    assert(n>=100 && numel(unique(trialIDs))==n && fs==250);

    % Xraw is [nTrials x 7 x 1250] at 250 Hz, time from -1.5 to <+3.5.
    % Post-cue fitting epoch exactly 0.5 <= t < 3.5 (750 points at 250Hz).
    idxPost = (1+round((0.5+1.5)*fs)):size(Xraw,3);
    assert(numel(idxPost)==750);
    % Match H IV2a loader: subtract EACH raw 250-Hz epoch channel mean
    % before resampling, then apply H 4-40 Hz filter and post-resample demean.
    xFitRaw=Xraw(:,:,idxPost);
    xFitRaw=xFitRaw-mean(xFitRaw,3);
    Xfit=I3_resampleEpochs(xFitRaw,250,100,300);
    Xfit=bandpassEpochs(Xfit,100,cfg.bandHz);
    Xfit=Xfit-mean(Xfit,3);
    xPhysRaw=Xraw-mean(Xraw,3);
    Xphys=I3_resampleEpochs(xPhysRaw,250,100,500);
    Xphys=bandpassEpochs(Xphys,100,cfg.bandHz);
    Xphys=Xphys-mean(Xphys,3);
    t=-1.5+(0:499)/100;
    inBase=t>=baseWindow(1) & t<baseWindow(2);
    inTask=t>=taskWindow(1) & t<taskWindow(2);
    assert(nnz(inBase)==50 && nnz(inTask)==200);
    fold=I3_stratifiedFolds(y,5,cfg.rngSeed+100*1);
    subjectTrial=cell(0,17);subjectSensor=cell(0,14);
    boundaryRows=cell(0,9);
    % Inner boundary estimation is UNSUPERVISED and TRAIN ONLY.
    for k=1:5
        tr=find(fold~=k);te=find(fold==k);
        assert(isempty(intersect(tr,te)) && all(ismember(unique(y(tr)),[1;2])));
        mdl=learnTSGCEWDModel(Xfit(tr,:,:),cfg.fs,cfg);
        assert(mdl.Ksignal==2 && numel(mdl.boundariesHz)==4 && ...
            abs(mdl.boundariesHz(3)-40)<1e-8 && ...
            mdl.boundariesHz(2)>4 && mdl.boundariesHz(2)<40, ...
            'Learned H-mode topology invalid.');
        fprintf('%s fold %d/5: fit n=%d test n=%d adaptive %.3f Hz fallback=%d\n', ...
            subj,k,numel(tr),numel(te),mdl.boundariesHz(2),mdl.fallbackUsed);
        refB=cell(1,2);refP=cell(1,2);
        for band=1:2
            [refB{band},refP{band}]=I3_windowPower( ...
                Xphys(te,:,:),cfg.fs,bandHz(band,:),inBase,inTask);
        end
        for j=1:3
            if j==1
                b=mdl.boundariesHz; fb=double(mdl.fallbackUsed);
            elseif j==2
                b=[0 13 40 50];fb=NaN;
            else
                b=[0 18 40 50];fb=NaN;
            end
            assert(all(diff(b)>0) && b(end)==50,'Invalid spectral supports');
            boundaryRows(end+1,:)={string(subj),k,string(conds(j)), ...
                numel(tr),numel(te),b(2),fb,b(3),cfg.fs}; %#ok<AGROW>
            mm=applyTSGCEWDFilterBank(Xphys(te,:,:),cfg.fs,b);
            assert(size(mm,4)==3 && all(isfinite(mm(:))));
            for ib=1:2
                % Original reference is the SAME for all boundary policies.
                for im=1:4
                    if im==1
                        signal=Xphys(te,:,:);
                        geo=1;
                    else
                        signal=mm(:,:,:,im-1);
                        geo=I3_geometricOverlap(b,im-1,bandHz(ib,:));
                    end
                    if im==1
                        bp=refB{ib};pp=refP{ib};
                    else
                        [bp,pp]=I3_windowPower(signal,cfg.fs,bandHz(ib,:),inBase,inTask);
                    end
                    db=10*log10((pp+eps)./(bp+eps));
                    ratios=pp./(refP{ib}+eps); % power ratio, NOT orthogonal energy allocation
                    for ix=1:numel(te)
                        if y(te(ix))==1
                            delta=db(ix,5)-db(ix,3); % left: C4 - C3
                        else
                            delta=db(ix,3)-db(ix,5); % right: C3 - C4
                        end
                        subjectTrial(end+1,:)={string(subj),trialIDs(te(ix)), ...
                            y(te(ix)),k,string(conds(j)),string(modeNames(im)), ...
                            string(bandNames(ib)),b(2),fb, ...
                            db(ix,3),db(ix,5),delta, ...
                            ratios(ix,3),ratios(ix,5), ...
                            bp(ix,3),pp(ix,3),geo}; %#ok<AGROW>
                    end
                    for cls=1:2
                        keep=(y(te)==cls);
                        for e=1:7
                            subjectSensor(end+1,:)={string(subj),k, ...
                                string(conds(j)),string(modeNames(im)), ...
                                string(bandNames(ib)),cls,string(labels(e)), ...
                                sum(keep),mean(db(keep,e)), ...
                                mean(ratios(keep,e)), ...
                                mean(bp(keep,e)),mean(pp(keep,e)),b(2),geo}; %#ok<AGROW>
                        end
                    end
                end
            end
        end
    end
    T=cell2table(subjectTrial,'VariableNames', ...
        {'Subject','OriginalTrialID','Class','HeldOutFold','Condition','Mode', ...
         'Band','BoundaryHz','Fallback','C3ERD_dB','C4ERD_dB', ...
         'ContraMinusIpsi_dB','C3ModeToRawPostPowerRatio', ...
         'C4ModeToRawPostPowerRatio','C3BaselinePower', ...
         'C3PostCuePower','GeometricBandOverlapFraction'});
    S=cell2table(subjectSensor,'VariableNames', ...
        {'Subject','HeldOutFold','Condition','Mode','Band','Class', ...
         'Electrode','NTrials','MeanERD_dB','ModeToRawPostPowerRatio', ...
         'MeanBaselinePower','MeanPostCuePower','BoundaryHz', ...
         'GeometricBandOverlapFraction'});
    B=cell2table(boundaryRows,'VariableNames', ...
        {'Subject','HeldOutFold','Condition','NTrain','NTest', ...
         'BoundaryHz','Fallback','ResidualCutoffHz','SamplingRate'});
    % Every trial is held out ONCE for each condition/mode/band.
    expectedRows=n*3*4*2;
    assert(height(T)==expectedRows, ...
        'Trial output count mismatch: expected %d, found %d',expectedRows,height(T));
    assert(height(S)==5*3*4*2*2*7 && height(B)==15, ...
        'Fold/sensor/boundary table count mismatch.');
    assert(all(isfinite(T.ContraMinusIpsi_dB)) && ...
        all(isfinite(T.C3ModeToRawPostPowerRatio)), ...
        'Nonfinite I3 physiology or power ratios');
    I3_checkOriginalIdentical(T,conds,modeNames,bandNames);
    Q=table(string(subj),n,sum(y==1),sum(y==2),checkMax, ...
        height(T),height(S), ...
        'VariableNames',{'Subject','Accepted','LeftHand','RightHand', ...
            'MaxAbsoluteI1RawEpochMismatch','TrialRows','SensorFoldRows'});
    subDir=fullfile(out,subj);if ~isfolder(subDir),mkdir(subDir);end
    writetable(T,fullfile(subDir,[subj '_I3_TRIAL_MODE_PHYSIOLOGY.csv']));
    writetable(S,fullfile(subDir,[subj '_I3_FOLD_SENSOR_SUMMARY.csv']));
    writetable(B,fullfile(subDir,[subj '_I3_BOUNDARY_FITS.csv']));
    save(fullfile(subDir,[subj '_I3_CONFIG.mat']), ...
        'cfg','baseWindow','taskWindow','bandHz','bandNames','modeNames', ...
        'labels','trialIDs','fold','excludedIDs','-v7');
    allTrial=[allTrial;T];allSensor=[allSensor;S]; %#ok<AGROW>
    allBoundary=[allBoundary;B];allQC=[allQC;Q]; %#ok<AGROW>
    % Frequent flush: keep completed subjects safe if a later one errors.
    writetable(allQC,fullfile(out,'I3_QC.csv'));
    writetable(allBoundary,fullfile(out,'I3_BOUNDARY_FITS.csv'));
    fprintf('%s saved: %d held-out trial-mode rows, %d sensor-fold rows.\n', ...
        subj,height(T),height(S));
    clear Xraw Xfit Xphys T S B
end

writetable(allTrial,fullfile(out,'I3_TRIAL_MODE_PHYSIOLOGY.csv'));
writetable(allSensor,fullfile(out,'I3_FOLD_SENSOR_SUMMARY.csv'));
I3_writeRetentionAudit(allTrial,base,out,mode);
U=I3_subjectSummaries(allTrial,conds,modeNames,bandNames);
writetable(U,fullfile(out,'I3_SUBJECT_MODE_LATERALITY.csv'));
I3_plotSubject(U,out);
fid=fopen(fullfile(out,'I3_METHOD_AND_QC.txt'),'w');
assert(fid>0);
fprintf(fid,['Experiment I3 -- 2026-10-14\n' ...
    'Source: exact CS-PMD/SVMB and filter-bank functions from RUN_EXPERIMENT_H.m.\n' ...
    'Data: IV2a TRAINING GDF AxxT, 769=left/770=right, rejected trials excluded.\n' ...
    'Participant-level 5-fold fold-out unsupervised adaptive boundary fits.\n' ...
    'H fit epoch [0.5,3.5), 100Hz resample and 4-40 Hz Butter filter, K=2.\n' ...
    'Held-out full epoch [-1.5,3.5), common processing, fixed boundary application.\n' ...
    'Reference [-0.75,-0.25), task [0.5,2.5) s, mu 8-13, beta 13-30.\n' ...
    'No claims of raw I1 numerical replay: this is 100Hz H-specific preprocessing.\n' ...
    'Mode-to-raw power ratio is NOT a conserved energy share.\n' ...
    'Small mode band-power denominators may create unstable dB responses.\n' ...
    'EWD per-epoch FFT, resampling and zero-phase filtering may temporally smear ERD.\n' ...
    'T-only physiological cohort differs from original H pooled T+E cohorts.\n' ...
    'I3 long epoch can exclude I1-accepted trials due solely to invalid extra tail.\n' ...
    'I3 extra exclusions are fully enumerated in I3_I1_VS_I3_RETENTION_QC.csv.\n' ...
    'Do not claim cortical-source identification, culture causality, or transfer.\n']);
fclose(fid);
fprintf('\n========== EXPERIMENT I3 %s COMPLETE ==========\n',upper(mode));
fprintf('Subjects=%d, held-out power rows=%d, sensor-fold rows=%d\n', ...
    height(allQC),height(allTrial),height(allSensor));
fprintf('Output: %s\n',out);
disp(U(U.Band=="beta_13_30" & U.Class==2 & U.Condition=="Adaptive", ...
    {'Subject','Mode','NTrials','MeanContraMinusIpsi_dB','MeanGeometricOverlap'}));
fprintf('Upload I3_QC.csv, I3_BOUNDARY_FITS.csv and I3_SUBJECT_MODE_LATERALITY.csv.\n');
end

function [X,y,originalIDs,fs,mismatch,excludedIDs]=I3_readAndVerify(pathGDF,pathMAT,cfg)
% Explicitly reconstruct ALL I1-accepted trial IDs/labels and verify the
% stored I1 raw epoch BEFORE checking the longer I3 segment. Only trials
% with missing/non-finite ADDITIONAL +3.0..+3.5s are excluded from I3.
old=load(pathMAT,'X','y','fs','times_sec','chanlabels','originalTrialNumber');
assert(isfield(old,'originalTrialNumber'),'I1 originalTrialNumber required.');
assert(size(old.X,2)==7 && numel(old.y)==size(old.X,1));
assert(old.fs==250 && numel(old.times_sec)==1126 && ...
    abs(old.times_sec(1)+1.5)<1e-12 && ...
    abs(old.times_sec(end)-3.0)<1e-10,'Unexpected I1 time axis.');
assert(isequal(upper(strtrim(string(old.chanlabels(:)))), ...
    upper(string(cfg.commonChannels(:)))),'I1 channel order changed.');
hdr=sopen(pathGDF,'r');
try
    fs=double(hdr.SampleRate);ev=hdr.EVENT;
    [raw,hdr]=sread(hdr);sclose(hdr);
catch ME
    try,sclose(hdr);catch,end
    rethrow(ME)
end
raw=double(raw);
assert(fs==250 && size(raw,2)>=22,'IV2a GDF geometry mismatch.');
typ=double(ev.TYP(:));pos=double(ev.POS(:));
assert(sum(typ==768)==288 && sum(typ==769)==72 && sum(typ==770)==72, ...
    'Unexpected IV2a cue counts.');
starts=sort(pos(typ==768));cue=find(ismember(typ,[769 770]));
rej=pos(typ==1023);
shortOffset=(-round(1.5*fs)):(round(3.0*fs));
longOffset=(-round(1.5*fs)):(round(3.5*fs)-1);
assert(numel(shortOffset)==1126 && numel(longOffset)==1250);
X=zeros(numel(cue),7,1250);y=zeros(numel(cue),1);
originalIDs=zeros(numel(cue),1);excludedIDs=zeros(0,1);
oldIDs=double(old.originalTrialNumber(:));oldY=double(old.y(:));
n=0;nI1=0;mismatch=0;
for j=1:numel(cue)
    cp=pos(cue(j));idx=find(starts<=cp,1,'last');
    assert(~isempty(idx) && abs(cp-starts(idx)-500)<=2, ...
        'Cue alignment changed in GDF.');
    if idx<numel(starts),nextStart=starts(idx+1);else,nextStart=inf;end
    if any(rej>=starts(idx) & rej<nextStart),continue;end
    oldSamples=cp+shortOffset;
    if oldSamples(1)<1 || oldSamples(end)>size(raw,1),continue;end
    shortSeg=raw(oldSamples,cfg.commonIndexIV2a);
    if any(~isfinite(shortSeg(:))),continue;end
    % One-for-one proof against already verified I1.
    nI1=nI1+1;
    assert(nI1<=numel(oldIDs) && oldIDs(nI1)==idx && ...
        oldY(nI1)==(1+(typ(cue(j))==770)), ...
        'Reconstructed I1 trial ID/order/label changed. STOP.');
    oldSeg=squeeze(old.X(nI1,:,:)).';
    mismatch=max(mismatch,max(abs(shortSeg(:)-oldSeg(:))));
    assert(mismatch<1e-7,'Original I1 sample mismatch: STOP.');
    fullSamples=cp+longOffset;
    if fullSamples(1)<1 || fullSamples(end)>size(raw,1)
        excludedIDs(end+1,1)=idx; %#ok<AGROW>
        continue;
    end
    tail=raw(fullSamples(1127:end),cfg.commonIndexIV2a);
    if any(~isfinite(tail(:)))
        excludedIDs(end+1,1)=idx; %#ok<AGROW>
        continue;
    end
    % Preserve original I1 samples without modification or replacement.
    n=n+1;
    X(n,:,:)=reshape([shortSeg;tail].',[1,7,1250]);
    y(n)=1+(typ(cue(j))==770);
    originalIDs(n)=idx;
end
assert(nI1==numel(oldIDs),'GDF did not reconstruct all verified I1 trials.');
X=X(1:n,:,:);y=y(1:n);originalIDs=originalIDs(1:n);
assert(n==numel(oldIDs)-numel(excludedIDs) && ...
    isequal(originalIDs,oldIDs(~ismember(oldIDs,excludedIDs))) && ...
    isequal(y,oldY(~ismember(oldIDs,excludedIDs))), ...
    'I3 exclusions not explained solely by extra-epoch integrity. STOP.');
assert(numel(unique(originalIDs))==n && all(isfinite(X(:))));
end

function [T,S,B,Q]=I3_loadVerifiedCache(folder,ss,base,rootQC)
% Refuse to reuse missing/inconsistent outputs from interrupted V1 run.
T=readtable(fullfile(folder,[ss '_I3_TRIAL_MODE_PHYSIOLOGY.csv']), ...
    'TextType','string');
S=readtable(fullfile(folder,[ss '_I3_FOLD_SENSOR_SUMMARY.csv']), ...
    'TextType','string');
B=readtable(fullfile(folder,[ss '_I3_BOUNDARY_FITS.csv']), ...
    'TextType','string');
C=load(fullfile(folder,[ss '_I3_CONFIG.mat']),'trialIDs','fold');
old=load(fullfile(base,ss,[ss 'T_LEFT_RIGHT_PRE_CUE.mat']), ...
    'originalTrialNumber','y');
n=numel(C.trialIDs);
assert(n>=100 && height(T)==24*n && height(S)==1680 && ...
    height(B)==15 && numel(C.fold)==n, ...
    'Corrupt/partial I3 cache: counts incorrect for %s.',ss);
assert(all(T.Subject==string(ss)) && all(S.Subject==string(ss)) && ...
    all(B.Subject==string(ss)), ...
    'Cached data mix subjects in %s.',ss);
ids=double(C.trialIDs(:));
assert(numel(unique(ids))==n && isequal(ids,double(old.originalTrialNumber(:))) && ...
    all(ismember(C.fold,1:5)) && numel(unique(C.fold))==5, ...
    'Existing I3 cache trial identities/folds do not match verified I1: %s',ss);
D=T(T.Condition=="Adaptive" & T.Mode=="Original" & ...
    T.Band=="mu_8_13",:);
assert(height(D)==n && isequal(sort(D.OriginalTrialID),sort(ids)) && ...
    isequal(sort(D.OriginalTrialID),sort(double(old.originalTrialNumber(:)))), ...
    'Cached held-out trial coverage does not match I1: %s',ss);
[tf,ix]=ismember(D.OriginalTrialID,double(old.originalTrialNumber(:)));
assert(all(tf) && isequal(double(D.Class(:)),double(old.y(ix))) && ...
    all(D.HeldOutFold==C.fold(ix)), ...
    'Cached trial classes or fold indices inconsistent: %s',ss);
assert(all(ismember(T.OriginalTrialID,ids)) && ...
    numel(unique(T.OriginalTrialID))==n && ...
    all(ismember(string(T.Condition),["Adaptive","Fixed13","Fixed18"])) && ...
    all(ismember(string(T.Mode),["Original","Mode1","Mode2","Residual"])), ...
    'Cached policies or trial IDs invalid for %s',ss);
assert(all(isfinite(T.ContraMinusIpsi_dB)) && ...
    all(isfinite(T.C3ModeToRawPostPowerRatio)) && ...
    all(isfinite(B.BoundaryHz)), ...
    'Cached numeric values invalid: %s',ss);
I3_checkOriginalIdentical(T,["Adaptive","Fixed13","Fixed18"], ...
    ["Original","Mode1","Mode2","Residual"],["mu_8_13","beta_13_30"]);
q=rootQC(rootQC.Subject==string(ss),:);
assert(height(q)==1 && q.Accepted==n && q.TrialRows==height(T) && ...
    q.SensorFoldRows==height(S) && q.MaxAbsoluteI1RawEpochMismatch<1e-7, ...
    'Cached Q/C inconsistent for %s',ss);
Q=q;
end

function I3_writeRetentionAudit(T,base,out,mode)
% Compare the actual final held-out trial IDs to independently verified I1.
ss=unique(string(T.Subject),'stable');
rr=cell(numel(ss),5);
for i=1:numel(ss)
    subj=char(ss(i));
    old=load(fullfile(base,subj,[subj 'T_LEFT_RIGHT_PRE_CUE.mat']), ...
        'originalTrialNumber','y');
    expected=double(old.originalTrialNumber(:));
    t=T(T.Subject==ss(i) & T.Condition=="Adaptive" & ...
        T.Mode=="Original" & T.Band=="mu_8_13",:);
    got=double(t.OriginalTrialID(:));
    assert(numel(got)==numel(unique(got)) && ...
        all(ismember(got,expected)), ...
        'Final retention includes unexpected/duplicated trial IDs: %s',subj);
    bad=expected(~ismember(expected,got));
    if isempty(bad),badText="";
    else,badText=strjoin(string(bad),',');end
    rr(i,:)={ss(i),numel(expected),numel(got),numel(bad),badText};
end
R=cell2table(rr,'VariableNames', ...
    {'Subject','I1Accepted','I3Accepted','ExtraEpochExcluded','ExcludedI1TrialIDs'});
assert(all(R.I1Accepted-R.I3Accepted==R.ExtraEpochExcluded));
if mode=="resume" || mode=="full"
    assert(height(R)==9,'Incomplete final 9-participant retention audit.');
end
writetable(R,fullfile(out,'I3_I1_VS_I3_RETENTION_QC.csv'));
fprintf('\n===== I3 EXTENDED EPOCH RETENTION AUDIT =====\n');
disp(R);
end

function Z=I3_resampleEpochs(X,srcFs,dstFs,outSamples)
[p,q]=rat(dstFs/srcFs,1e-10);
n=size(X,1);nc=size(X,2);Z=zeros(n,nc,outSamples);
for i=1:n
    Xi=squeeze(X(i,:,:)).';
    Yi=resample(Xi,p,q);
    assert(size(Yi,1)==outSamples,'Resample changed epoch geometry');
    Z(i,:,:)=Yi.';
end
end

function fold=I3_stratifiedFolds(y,K,seed)
% Verbatim fold construction / seeding rule from B_stratifiedFolds in H.
old=rng;cleanup=onCleanup(@()rng(old));rng(seed,'twister');
fold=zeros(numel(y),1);
for cl=[1 2]
    idx=find(y==cl);idx=idx(randperm(numel(idx)));
    for i=1:numel(idx),fold(idx(i))=mod(i-1,K)+1;end
end
assert(all(fold>0));
end

function [bp,pp]=I3_windowPower(X,fs,bandHz,maskB,maskP)
% [n x 7 x 500] -> two [n x 7] powers; identical filters for raw/modes.
[n,nc,nT]=size(X);
assert(nc==7 && nT==500 && fs==100);
[b,a]=butter(4,bandHz/(fs/2),'bandpass');
% Filter along TIME as one 500 x (n*7) matrix; no cross-trial filtering.
Z=reshape(permute(X,[3 2 1]),nT,[]);
F=filtfilt(b,a,Z);
F=permute(reshape(F,nT,nc,n),[3 2 1]);
bp=mean(F(:,:,maskB).^2,3);
pp=mean(F(:,:,maskP).^2,3);
assert(isequal(size(bp),[n 7]) && all(isfinite(bp(:))) && ...
    all(isfinite(pp(:))) && all(bp(:)>=0) && all(pp(:)>=0));
end

function geo=I3_geometricOverlap(bounds,mode,band)
% Support overlap only; not measured power (transition functions are smooth).
low=bounds(mode);high=bounds(mode+1);
geo=max(0,min(high,band(2))-max(low,band(1)))/(band(2)-band(1));
end

function I3_checkOriginalIdentical(T,conds,modeNames,bandNames)
% Confirm one and only one raw reference exists per condition/trial/band.
for ib=1:numel(bandNames)
    for j=2:3
        a=T(T.Condition==conds(1) & T.Mode==modeNames(1) & ...
            T.Band==bandNames(ib),:);
        b=T(T.Condition==conds(j) & T.Mode==modeNames(1) & ...
            T.Band==bandNames(ib),:);
        [ok,ix]=ismember(a.OriginalTrialID,b.OriginalTrialID);
        assert(all(ok) && height(a)==height(b) && ...
            max(abs(a.ContraMinusIpsi_dB-b.ContraMinusIpsi_dB(ix)))<1e-9, ...
            'Original EEG reference changed between spectral controls.');
    end
end
end

function U=I3_subjectSummaries(T,conds,modeNames,bandNames)
ss=unique(T.Subject,'stable');rr=cell(0,13);
for is=1:numel(ss)
 for c=1:3
  for m=1:4
   for ib=1:2
    for cls=1:2
     D=T(T.Subject==ss(is) & T.Condition==conds(c) & ...
        T.Mode==modeNames(m) & T.Band==bandNames(ib) & T.Class==cls,:);
     assert(height(D)>0,'Missing subject group in I3');
     if cls==1,contra=D.C4ERD_dB;ipsi=D.C3ERD_dB;
     else,contra=D.C3ERD_dB;ipsi=D.C4ERD_dB;end
     rr(end+1,:)={ss(is),conds(c),modeNames(m),bandNames(ib), ...
        cls,height(D),mean(D.C3ERD_dB),mean(D.C4ERD_dB), ...
        mean(D.ContraMinusIpsi_dB),mean(contra),mean(ipsi), ...
        mean(0.5*(D.C3ModeToRawPostPowerRatio+ ...
                D.C4ModeToRawPostPowerRatio)), ...
        mean(D.GeometricBandOverlapFraction)}; %#ok<AGROW>
    end
   end
  end
 end
end
U=cell2table(rr,'VariableNames',{'Subject','Condition','Mode','Band', ...
    'Class','NTrials','MeanC3ERD_dB','MeanC4ERD_dB', ...
    'MeanContraMinusIpsi_dB','MeanContraERD_dB','MeanIpsiERD_dB', ...
    'MeanModeToRawPostPowerRatio','MeanGeometricOverlap'});
end

function I3_plotSubject(U,out)
try
 ss=unique(U.Subject,'stable');
 f=figure('Visible','off','Color','w','Position',[50 50 1200 700]);
 for ib=1:2
  subplot(1,2,ib);
  freqs=["mu_8_13","beta_13_30"];
  subjPlot=U(U.Band==freqs(ib) & ...
      U.Class==2 & U.Mode~="Residual",:);
  % Group means over participants by condition/mode.
  means=zeros(3,3);
  cc=["Adaptive","Fixed13","Fixed18"];
  mm=["Original","Mode1","Mode2"];
  for ic=1:3
   for im=1:3
    x=subjPlot(subjPlot.Condition==cc(ic) & subjPlot.Mode==mm(im),:);
    assert(height(x)==numel(ss));
    means(ic,im)=mean(x.MeanContraMinusIpsi_dB);
   end
  end
  bar(means);grid on;yline(0,'k--');
  xticks(1:3);xticklabels({'Adaptive','Fixed 13','Fixed 18'});
  ylabel('Right-hand C3 minus C4 (dB)');
  if ib==1,title('8-13 Hz: descriptive participant mean');
  else,title('13-30 Hz: descriptive participant mean');end
  legend({'Original','Mode 1','Mode 2'},'Location','best');
 end
 exportgraphics(f,fullfile(out,'I3_MODE_PHYSIOLOGY_OVERVIEW.png'), ...
    'Resolution',200);
 close(f);
catch ME
 warning('I3 overview figure failed (CSV results remain): %s',ME.message);
end
end

% BEGIN ORIGINAL H FUNCTIONS (VERBATIM EXCEPT COPYING CONTEXT)
function Xout = bandpassEpochs(X, fs, bandHz)
    % X: trials x channels x time. Filtering uses fixed, pre-specified bands;
    % no label/test information is learned here.
    Xout = zeros(size(X));
    Wn = bandHz ./ (fs/2);
    Wn(1) = max(Wn(1), 0.001);
    Wn(2) = min(Wn(2), 0.999);
    if Wn(2) <= Wn(1)
        error('Invalid bandpass band: %.2f-%.2f Hz', bandHz(1), bandHz(2));
    end
    [b,a] = butter(4, Wn, 'bandpass');
    for i = 1:size(X,1)
        Xi = squeeze(X(i,:,:))';      % time x channels
        Yi = filtfilt(b,a,double(Xi));
        Xout(i,:,:) = Yi';
    end
end


function model = learnTSGCEWDModel(X, fs, cfg)
    % X: trials x channels x time
    % This function uses the corrected synthetic-stage CS-PMD automatic-K logic.
    % It does not use labels, validation trials, true K, or true boundaries.
    [nTrial, nChan, nT] = size(X);
    nfft = max(512, 2^nextpow2(nT));
    fFull = (0:(nfft/2)) * fs / nfft;
    bandMask = fFull >= cfg.evidenceBandHz(1) & fFull <= cfg.evidenceBandHz(2);
    f = fFull(bandMask);
    nF = numel(f);

    Psum = zeros(1, nF);
    trialMeanP = zeros(nTrial, nF);
    Fcoef = complex(zeros(nTrial, nChan, nF));

    for r = 1:nTrial
        Xi = squeeze(X(r,:,:));              % channels x time
        Fi = fft(Xi, nfft, 2);
        Fi = Fi(:, 1:(nfft/2+1));
        FiBand = Fi(:, bandMask);
        Pi = abs(FiBand).^2;
        PiNorm = Pi ./ (sum(Pi, 2) + eps);
        Psum = Psum + sum(PiNorm, 1);
        trialMeanP(r,:) = mean(PiNorm, 1);
        Fcoef(r,:,:) = FiBand;
    end

    Pbar = Psum ./ (nTrial * nChan + eps);

    kappa = zeros(1, nF);
    for fi = 1:nF
        A = squeeze(Fcoef(:,:,fi));           % trials x channels
        S = (A' * A) ./ max(nTrial, 1);       % Hermitian cross-spectral matrix
        trS = real(trace(S));
        if trS <= eps
            kappa(fi) = 0;
        else
            ev = eig((S + S')/2);
            kappa(fi) = max(real(ev)) / (trS + eps);
        end
    end

    stab = zeros(1, nF);
    for fi = 1:nF
        mu = mean(trialMeanP(:,fi));
        sd = std(trialMeanP(:,fi));
        stab(fi) = 1 / (1 + sd/(mu + eps));
    end

    Pn = normalize01(smoothVector(Pbar, cfg.consensusSmoothBins));
    Kn = normalize01(smoothVector(kappa, cfg.consensusSmoothBins));
    Sn = normalize01(smoothVector(stab, cfg.consensusSmoothBins));

    Q = (Pn .^ cfg.alphaPower) .* ((cfg.consensusFloor + Kn) .^ cfg.betaCoherence) .* ...
        ((cfg.consensusFloor + Sn) .^ cfg.gammaStability);
    Q = normalize01(smoothVector(Q, cfg.consensusSmoothBins));

    [peakAnchors, Ksignal, sel] = estimateKandPeaks_CSPMD(f, Q, Pn, Kn, Sn, cfg);
    peakAnchors = sort(peakAnchors(:)');

    internalBoundaries = zeros(1, max(Ksignal-1,0));
    for i = 1:(Ksignal-1)
        internalBoundaries(i) = svmbBoundary(f, Q, Pn, Kn, Sn, peakAnchors(i), peakAnchors(i+1), cfg);
    end

    boundariesHz = [0, internalBoundaries, cfg.residualCutoffHz, fs/2];
    boundariesHz = enforceIncreasingBoundaries(boundariesHz, fs);

    model = struct();
    model.fEvidence = f;
    model.Pn = Pn;
    model.Kn = Kn;
    model.Sn = Sn;
    model.Q = Q;
    model.peakAnchorsHz = peakAnchors;
    model.peakScores = sel.peakQuality;
    model.boundariesHz = boundariesHz;
    model.Ksignal = Ksignal;                  % signal K from CS-PMD peak anchors
    model.Ktotal = numel(boundariesHz) - 1;    % includes residual filter
    model.residualModes = model.Ktotal - model.Ksignal;
    model.modeDiscovery = sel.modeDiscovery;
    model.boundarySource = "SVMB-" + sel.boundarySource;
    model.fallbackUsed = sel.fallbackUsed;
    model.KSelectionScore = sel.KSelectionScore;
end

function [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(f,q,p,c,s,cfg)
    % Coherence-Stability Persistent Mode Discovery (CS-PMD), adapted from
    % the corrected synthetic validation code. No true K or true boundary is used.
    q = normalize01(q(:).');
    p = normalize01(p(:).');
    c = normalize01(c(:).');
    s = normalize01(s(:).');
    f = f(:).';

    minK = min(cfg.K_signal_range);
    maxK = max(cfg.K_signal_range);
    df = mean(diff(f));

    support = normalize01(0.50*q + 0.18*p + 0.18*c + 0.14*s);
    csGate = 0.35 + 0.35*c + 0.30*s;
    robustSupport = normalize01(support .* csGate);

    scaleWins = unique(max(3, round(cfg.consensusSmoothBins .* cfg.persistenceScales)));
    for ii = 1:numel(scaleWins)
        if mod(scaleWins(ii),2)==0, scaleWins(ii)=scaleWins(ii)+1; end
    end
    scaleCurves = zeros(numel(scaleWins),numel(f));
    for ii = 1:numel(scaleWins)
        scaleCurves(ii,:) = normalize01(smoothVector(robustSupport,scaleWins(ii)));
    end

    fine = scaleCurves(1,:);
    ispk = false(size(fine));
    ispk(2:end-1) = fine(2:end-1)>fine(1:end-2) & fine(2:end-1)>=fine(3:end);
    loc = find(ispk);

    if ~isempty(loc)
        localProm = zeros(size(loc));
        for ii = 1:numel(loc)
            j = loc(ii);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            localProm(ii) = fine(j) - min(fine(L:R));
        end
        minAbs = max(cfg.peakAbsThreshold, cfg.peakRelativeThreshold*max(fine));
        keep = fine(loc)>=minAbs & localProm>=cfg.peakLocalPromFrac;
        loc = loc(keep);
    end

    numDetected = numel(loc);
    fallbackUsed = false;
    source = "CS-PMD-persistent";

    if isempty(loc)
        fallbackUsed = true;
        source = "CS-PMD-weighted-cluster-fallback";
        Ksig = minK;
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    else
        candF = f(loc);
        candFine = fine(loc);
        candP = interp1(f,p,candF,'linear','extrap');
        candC = interp1(f,c,candF,'linear','extrap');
        candS = interp1(f,s,candF,'linear','extrap');

        candPersistence = zeros(size(candF));
        for jj = 1:numel(candF)
            hits = 0;
            vals = zeros(1,numel(scaleWins));
            for sc = 1:numel(scaleWins)
                yc = scaleCurves(sc,:);
                pk = false(size(yc));
                pk(2:end-1) = yc(2:end-1)>yc(1:end-2) & yc(2:end-1)>=yc(3:end);
                near = find(pk & abs(f-candF(jj))<=cfg.persistenceMatchHz);
                if ~isempty(near)
                    hits = hits + 1;
                    vals(sc) = max(yc(near));
                else
                    [~,nearest] = min(abs(f-candF(jj)));
                    vals(sc) = yc(nearest);
                end
            end
            candPersistence(jj) = 0.60*(hits/numel(scaleWins)) + 0.40*mean(vals);
        end

        candProm = zeros(size(candF));
        for jj = 1:numel(candF)
            j = loc(jj);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            candProm(jj) = fine(j) - min(fine(L:R));
        end
        candProm = normalize01(candProm);

        peakQuality = candFine .* ...
            (0.35 + 0.25*candC + 0.25*candS + 0.15*candP) .* ...
            (0.50 + 0.50*candPersistence) .* ...
            (0.50 + 0.50*candProm);
        peakQuality = normalize01(peakQuality);

        qualityFloor = max(cfg.peakQualityMinFrac, 0.20*max(peakQuality));
        keep = candPersistence >= cfg.persistenceMin & peakQuality >= qualityFloor;
        if sum(keep) < minK
            keep = peakQuality >= qualityFloor;
        end

        candF = candF(keep);
        peakQuality = peakQuality(keep);

        if numel(candF) < minK
            fallbackUsed = true;
            source = "CS-PMD-coverage-repair";
            Ksig = minK;
            peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
            peakQuality = ones(size(peaks));
        else
            [~,ord] = sort(peakQuality,'descend');
            candF = candF(ord); peakQuality = peakQuality(ord);
            selected = [];
            selectedQ = [];
            for jj = 1:numel(candF)
                if isempty(selected) || all(abs(candF(jj)-selected)>=cfg.peakMinDistanceHz)
                    selected(end+1) = candF(jj); %#ok<AGROW>
                    selectedQ(end+1) = peakQuality(jj); %#ok<AGROW>
                end
                if numel(selected) >= maxK, break; end
            end
            selected = selected(:).'; selectedQ = selectedQ(:).';

            if numel(selected) < minK
                fallbackUsed = true;
                source = "CS-PMD-cluster-repair";
                Ksig = minK;
                peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
                peakQuality = ones(size(peaks));
            else
                maxCandK = min(numel(selected),maxK);
                totalQ = sum(selectedQ(1:maxCandK)) + eps;
                cumQ = cumsum(selectedQ(1:maxCandK)) / totalQ;
                Kcoverage = find(cumQ >= cfg.peakEnergyCoverage, 1, 'first');
                if isempty(Kcoverage), Kcoverage = maxCandK; end
                Kcoverage = max(minK,min(Kcoverage,maxCandK));

                bestScore = -inf;
                bestK = Kcoverage;
                for K = minK:maxCandK
                    pk = sort(selected(1:K));
                    qk = selectedQ(1:K);
                    sepPenalty = 0;
                    if K>1
                        sepPenalty = sum(max(0,cfg.mergeMinModeWidthHz-diff(pk))) / cfg.mergeMinModeWidthHz;
                    end
                    coverageGain = sum(qk)/totalQ;
                    score = coverageGain - cfg.modelPenalty*K - 0.08*sepPenalty;
                    if K == Kcoverage
                        score = score + 0.04;
                    end
                    if score > bestScore
                        bestScore = score;
                        bestK = K;
                    end
                end

                Ksig = bestK;
                % CRITICAL: quality and anchor must retain their pairing after sort.
                [peaks, peakSortOrder] = sort(selected(1:Ksig));
                peakQuality = selectedQ(peakSortOrder);
            end
        end
    end

    if numel(peaks) > minK
        [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,robustSupport,peaks,peakQuality,cfg,minK);
    end

    Ksig = numel(peaks);
    if numel(unique(round(peaks,3))) < Ksig
        fallbackUsed = true;
        source = "CS-PMD-quantile-repair";
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    end

    sel = struct();
    sel.K_signal = Ksig;
    sel.fallbackUsed = fallbackUsed;
    sel.numDetectedPeaks = numDetected;
    sel.peaksHz = peaks;
    sel.peakQuality = peakQuality;
    sel.boundarySource = source;
    sel.modeDiscovery = "CS-PMD-autoK-synthetic-matched";
    sel.KSelectionScore = sum(interp1(f,robustSupport,peaks,'linear','extrap')) - cfg.modelPenalty*Ksig;
end

function [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,support,peaks,peakQuality,cfg,minK)
    [peaks, peakSortOrder] = sort(peaks(:).');
    peakQuality = peakQuality(:).';
    if numel(peakQuality) ~= numel(peaks)
        peakQuality = interp1(f,support,peaks,'linear','extrap');
    else
        peakQuality = peakQuality(peakSortOrder);
    end

    changed = true;
    while changed && numel(peaks) > minK
        changed = false;
        K = numel(peaks);
        removeIdx = [];

        for i = 2:K-1
            neigh = max(peakQuality([i-1 i+1]));
            if peakQuality(i) < cfg.mergeWeakPeakRatio * neigh
                removeIdx = i;
                break;
            end
        end

        if isempty(removeIdx)
            d = diff(peaks);
            [minD,di] = min(d);
            if minD < cfg.mergeMinModeWidthHz
                if peakQuality(di) <= peakQuality(di+1)
                    removeIdx = di;
                else
                    removeIdx = di+1;
                end
            end
        end

        if isempty(removeIdx)
            for i = 1:K-1
                idx = f>=peaks(i) & f<=peaks(i+1);
                if any(idx)
                    valley = min(support(idx));
                    pkMin = min(peakQuality(i),peakQuality(i+1));
                    depth = pkMin - valley;
                    if depth < cfg.mergeShallowValleyFrac * max(peakQuality)
                        if peakQuality(i) <= peakQuality(i+1)
                            removeIdx = i;
                        else
                            removeIdx = i+1;
                        end
                        break;
                    end
                end
            end
        end

        if ~isempty(removeIdx) && numel(peaks)-1 >= minK
            peaks(removeIdx) = [];
            peakQuality(removeIdx) = [];
            changed = true;
        end
    end
end

function peaks = evidenceClusterPeaks(f,score,K)
    f = f(:); score = normalize01(score(:));
    w = score.^2; w(score<0.05) = 0;
    if sum(w)<=eps
        peaks = linspace(min(f)+1,max(f)-1,K);
        return;
    end
    w = w/sum(w);
    centres = weightedQuantile(f,w,linspace(0.15,0.85,K));
    centres = centres(:)';
    for iter = 1:60
        D = abs(f-centres);
        [~,lab] = min(D,[],2);
        newC = centres;
        for k = 1:K
            id = lab==k;
            if sum(w(id))>eps
                newC(k) = sum(f(id).*w(id))/sum(w(id));
            end
        end
        newC = sort(newC);
        if max(abs(newC-centres))<1e-4, break; end
        centres = newC;
    end
    D = abs(f-centres); [~,lab] = min(D,[],2);
    peaks = zeros(1,K);
    for k = 1:K
        id = lab==k;
        if ~any(id)
            peaks(k) = centres(k);
        else
            ff = f(id); ss = score(id); [~,mx] = max(ss); peaks(k) = ff(mx);
        end
    end
    peaks = sort(peaks);
end

function q = weightedQuantile(x,w,probs)
    [x,ord] = sort(x(:)); w = w(ord); cw = cumsum(w)/sum(w); q = zeros(size(probs));
    for i = 1:numel(probs)
        idx = find(cw>=probs(i),1,'first');
        if isempty(idx), q(i) = x(end); else, q(i) = x(idx); end
    end
end

function bhz = svmbBoundary(f,curve,pbar,kappa,stab,lp,rp,cfg)
    f = f(:).'; curve = curve(:).'; pbar = pbar(:).'; kappa = kappa(:).'; stab = stab(:).';
    L = lp + cfg.valleyGuardHz; R = rp - cfg.valleyGuardHz;
    if R<=L, bhz = (lp+rp)/2; return; end
    idx = f>=L & f<=R;
    if ~any(idx), bhz = (lp+rp)/2; return; end
    ff = f(idx);
    V = 0.55*normalize01(curve(idx)) + 0.20*normalize01(pbar(idx)) + ...
        0.15*normalize01(kappa(idx)) + 0.10*normalize01(stab(idx));
    V = normalize01(V);
    thr = min(V) + cfg.valleyQuantile*(max(V)-min(V)+eps);
    low = V<=thr;
    if ~any(low)
        [~,ord] = sort(V,'ascend'); low = false(size(V));
        low(ord(1:max(3,round(cfg.lowValleyFallbackFrac*numel(ord))))) = true;
    end
    fLow = ff(low); vLow = V(low);
    mid = (lp+rp)/2; span = max(rp-lp,eps);
    mass = (max(vLow)-vLow+eps).*exp(-cfg.centerBiasStrength*((fLow-mid)./(0.5*span)).^2) ./ ...
           (1+cfg.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));
    if sum(mass)<=eps, bhz = median(fLow); else, bhz = sum(fLow.*mass)/sum(mass); end
    bhz = max(L,min(R,bhz));
end

function b = enforceIncreasingBoundaries(b, fs)
    b = b(:)';
    b(1) = 0;
    b(end) = fs/2;
    for i = 2:numel(b)
        if b(i) <= b(i-1) + 0.25
            b(i) = b(i-1) + 0.25;
        end
    end
    if b(end-1) >= fs/2
        b(end-1) = fs/2 - 0.25;
    end
end

function modes = applyTSGCEWDFilterBank(X, fs, boundariesHz)
    % Smooth tight-frame-like empirical-wavelet filter bank.
    % X: trials x channels x time
    [nTrial, nChan, nT] = size(X);
    K = numel(boundariesHz) - 1;
    modes = zeros(nTrial, nChan, nT, K);

    f = (0:nT-1) * fs / nT;
    fSym = min(f, fs - f);
    tau = 1.50;
    H = buildTightFilters(fSym, boundariesHz, fs, tau);

    for k = 1:K
        mask = H(k,:);
        for r = 1:nTrial
            Xi = squeeze(X(r,:,:));
            Yi = real(ifft(fft(Xi, [], 2) .* mask, [], 2));
            modes(r,:,:,k) = Yi;
        end
    end
end

function H = buildTightFilters(freqFold,b,fs,tau)
    K = numel(b)-1; N = numel(freqFold); U = zeros(K,N);
    for k = 1:K
        if k==1, L = ones(1,N); else, L = smoothRise(freqFold,b(k),tau); end
        if k==K, Rw = ones(1,N); else, Rw = smoothFall(freqFold,b(k+1),tau); end
        U(k,:) = L.*Rw;
    end
    H = U ./ sqrt(sum(U.^2,1)+eps);
    H(:,freqFold<0 | freqFold>fs/2) = 0;
end

function y = smoothRise(f,c,tau)
    y = zeros(size(f)); y(f>=c+tau)=1;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5-0.5*cos(pi*u);
end

function y = smoothFall(f,c,tau)
    y = ones(size(f)); y(f>=c+tau)=0;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5+0.5*cos(pi*u);
end


function y = smoothVector(x, win)
    % Robust moving-average smoother used by CS-PMD evidence curves.
    % This local function is included so the script is fully self-contained.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    if nargin < 2 || isempty(win) || ~isfinite(win)
        y = x;
    else
        win = max(1, round(win));
        if win <= 1 || numel(x) <= 2
            y = x;
        else
            if mod(win, 2) == 0
                win = win + 1;
            end
            win = min(win, numel(x));
            if mod(win, 2) == 0
                win = max(1, win - 1);
            end
            if exist('smoothdata', 'file') == 2
                y = smoothdata(x, 'movmean', win);
            else
                pad = floor(win/2);
                xp = [repmat(x(1), 1, pad), x, repmat(x(end), 1, pad)];
                kernel = ones(1, win) / win;
                y = conv(xp, kernel, 'valid');
            end
        end
    end
    if wasColumn
        y = y(:);
    end
end

function y = normalize01(x)
    % Robust min-max normalization to [0, 1].
    % Keeps NaNs out of the scaling calculation and replaces nonfinite output by 0.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    finiteMask = isfinite(x);
    y = zeros(size(x));
    if any(finiteMask)
        xf = x(finiteMask);
        xmin = min(xf);
        xmax = max(xf);
        den = xmax - xmin;
        if den > eps
            y(finiteMask) = (xf - xmin) ./ den;
        else
            y(finiteMask) = 0;
        end
    end
    y(~isfinite(y)) = 0;
    if wasColumn
        y = y(:);
    end
end


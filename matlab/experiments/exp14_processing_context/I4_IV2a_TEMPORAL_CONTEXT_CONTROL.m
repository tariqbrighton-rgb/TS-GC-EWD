function I4_IV2a_TEMPORAL_CONTEXT_CONTROL(runMode)
% I4: TEMPORAL FILTERING CONTEXT SENSITIVITY, original IV2a T recordings.
% Royal Society / NSFC TS-GC-EWD supplemental physiology control.
% Modes: 'preflight', 'pilot' (A01), 'full' (A01-A09).
%
% Crucial design:
%   A. Reference = existing I3 held-out 5-second [-1.5,3.5) epoch
%      measurements, unchanged, loaded directly from saved I3 CSVs.
%   B. Sensitivity = EEG sampled from the ORIGINAL CONTINUOUS GDF using
%      9-second [-3.5,5.5) contexts. The entire resampling, 4-40-Hz
%      filtering, frozen TS-GC-EWD FFT bank, and 8-13 / 13-30-Hz power
%      filters are run on these LONGER RECORDING SEGMENTS. Then the SAME
%      baseline [-0.75,-0.25) and imagery [0.5,2.5) are evaluated.
%   C. Only the finite, verified extended-context subset is compared,
%      INCLUDING re-estimation of reference means on the identical subset.
%   D. BoundaryHz and HeldOutFold are REUSED FROM I3. NO boundary refits,
%      label leakage, changes of folds, or alterations to I3 outputs.
%   E. Long-context processing is NOT a whole-recording filter, and
%      zero-phase filters remain acausal. It tests epoch-edge sensitivity,
%      NOT the absence of all temporal smearing or biological causality.
%   F. Missing/invalid context is EXCLUDED, never imputed. All exclusions
%      are saved. Original I3 retained-trial population remains 1162.
%
% Need BioSig, Signal Processing Toolbox, EXPERIMENT_B_CONFIG on path,
% original IV2a GDFs, original I1 MATs, original I3 participant outputs.
% Run pilot first; inspect results prior to full cohort.

if nargin<1 || isempty(runMode),runMode='preflight';end
runMode=lower(string(runMode));
assert(isscalar(runMode) && any(runMode==["preflight","pilot","full"]), ...
    'Modes must be preflight, pilot, full.');
assert(exist('EXPERIMENT_B_CONFIG','file')==2, 'Missing EXPERIMENT_B_CONFIG on MATLAB path.');
assert(exist('sopen','file')==2 && exist('sread','file')==2, 'BioSig is not on MATLAB path.');
assert(exist('resample','file')==2 && exist('filtfilt','file')==2 && exist('butter','file')==2, ...
    'Signal Processing Toolbox is required.');
cfg=EXPERIMENT_B_CONFIG();
assert(cfg.fs==100 && cfg.fsExpected==250 && isequal(cfg.bandHz,[4 40]) && ...
    isequal(cfg.commonIndexIV2a,[3 5 8 10 12 15 17]), ...
    'Frozen experiment configuration changed. STOP.');
home=getenv('USERPROFILE');
assert(~isempty(home),'This runner expects Windows MATLAB.');
base=fullfile(home,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS');
i1Root=fullfile(base,'IV2a_ALL9_TRAINING_20261014');
i3Root=fullfile(base,'I3_TSGCEWD_MODE_PHYSIOLOGY_V1','FULL_ALL9');
assert(isfolder(i1Root) && isfolder(i3Root),'Missing verified I1/I3 results folders.');
for sid=1:9
    subject=sprintf('A%02d',sid);
    assert(isfile(fullfile(cfg.paths.IV2a,[subject 'T.gdf'])), 'GDF missing: %s',subject);
    assert(isfile(fullfile(i1Root,subject,[subject 'T_LEFT_RIGHT_PRE_CUE.mat'])), ...
        'Verified I1 MAT missing: %s',subject);
    for name={[subject '_I3_TRIAL_MODE_PHYSIOLOGY.csv'], ...
              [subject '_I3_BOUNDARY_FITS.csv'],[subject '_I3_CONFIG.mat']}
        assert(isfile(fullfile(i3Root,subject,name{1})), ...
            'I3 output missing: %s %s',subject,name{1});
    end
end
fprintf('\n===== I4 TEMPORAL-CONTEXT PREFLIGHT =====\n');
fprintf('PASS: nine GDFs + verified I1 MATs + original I3 fold/boundary files.\n');
fprintf('Saved boundaries and held-out fold memberships remain frozen.\n');
fprintf('Original context: [-1.5,3.5); extended context: [-3.5,5.5) seconds.\n');
fprintf('No original I1, I2, I3 results will be modified.\n');
% Small executable algebra/geometry preflight. This is NOT a test on GDF.
checkX=reshape(sin((1:2*7*900)/37),2,7,900);
checkM=I4_filterBank(checkX,100,[0 13 40 50]);
assert(isequal(size(checkM),[2 7 900 3]) && all(isfinite(checkM(:))), ...
    'Frozen filter-bank geometry failed synthetic preflight.');
[checkBase,checkTask]=I4_power(checkX,100,[13 30], ...
    (-3.5+(0:899)/100>=-0.75 & -3.5+(0:899)/100<-0.25), ...
    (-3.5+(0:899)/100>=0.5 & -3.5+(0:899)/100<2.5));
assert(isequal(size(checkBase),[2 7]) && isequal(size(checkTask),[2 7]));
fprintf('PASS: synthetic EWD and bandpower geometry.\n');
if runMode=="preflight"
    fprintf('NEXT: I4_IV2a_TEMPORAL_CONTEXT_CONTROL(''pilot'')\n');
    return;
end

if runMode=="pilot",subjectIDs=1;folder='PILOT_A01';
else,subjectIDs=1:9;folder='FULL_ALL9';end
out=fullfile(base,'I4_LONG_CONTEXT_TEMPORAL_CONTROL_20261014',folder);
if ~isfolder(out),mkdir(out);end
subjectResults=table();trialResults=table();qcResults=table();exclusionResults=table();
policies=["Adaptive","Fixed13","Fixed18"];
modes=["Original","Mode1","Mode2","Residual"];
bands=["mu_8_13","beta_13_30"];
bandHz=[8 13;13 30];
fs0=250; fs1=100;
longStart=-3.5; longEnd=5.5;
longOff=round(longStart*fs0):(round(longEnd*fs0)-1);
assert(numel(longOff)==2250);
tLong=longStart+(0:899)/fs1;
bMask=(tLong>=-0.75 & tLong<-0.25);
pMask=(tLong>=0.5 & tLong<2.5);
assert(nnz(bMask)==50 && nnz(pMask)==200);

for si=1:numel(subjectIDs)
    sid=subjectIDs(si);subj=string(sprintf('A%02d',sid));s=char(subj);
    fprintf('\n===== I4 %s (%d/%d) =====\n',s,si,numel(subjectIDs));
    old=load(fullfile(i1Root,s,[s 'T_LEFT_RIGHT_PRE_CUE.mat']), ...
        'X','y','fs','originalTrialNumber','cueSample');
    assert(old.fs==fs0 && size(old.X,2)==7 && size(old.X,3)==1126 && ...
        isfield(old,'originalTrialNumber') && isfield(old,'cueSample'), ...
        'Incorrect or incomplete I1 input: %s',s);
    cfgSaved=load(fullfile(i3Root,s,[s '_I3_CONFIG.mat']), ...
        'trialIDs','fold');
    trialIDs=double(cfgSaved.trialIDs(:));fold=double(cfgSaved.fold(:));
    assert(numel(unique(trialIDs))==numel(trialIDs) && ...
        numel(fold)==numel(trialIDs) && all(ismember(fold,1:5)), ...
        'I3 trial identities or folds invalid: %s',s);
    [found,ii]=ismember(trialIDs,double(old.originalTrialNumber(:)));
    assert(all(found) && numel(unique(ii))==numel(ii), ...
        'I3 trial identities do not match I1: %s',s);
    class=double(old.y(ii));cueSamples=double(old.cueSample(ii));
    assert(all(ismember(class,[1 2])));

    T3=readtable(fullfile(i3Root,s,[s '_I3_TRIAL_MODE_PHYSIOLOGY.csv']), ...
        'TextType','string');
    B3=readtable(fullfile(i3Root,s,[s '_I3_BOUNDARY_FITS.csv']), ...
        'TextType','string');
    assert(height(T3)==numel(trialIDs)*24 && height(B3)==15, ...
        'Unexpected I3 trial or boundary rows: %s',s);
    assert(all(T3.Subject==subj) && all(B3.Subject==subj));
    assert(isequal(sort(unique(T3.OriginalTrialID)),sort(trialIDs)));
    % Construct a unique four-dimensional lookup, avoiding repeated full
    % table searches and ensuring there are no missing/duplicate I3 rows.
    [okID,iID]=ismember(double(T3.OriginalTrialID),trialIDs);
    [okP,iP]=ismember(T3.Condition,policies);
    [okM,iM]=ismember(T3.Mode,modes);
    [okB,iB]=ismember(T3.Band,bands);
    assert(all(okID & okP & okM & okB), ...
        'Unexpected trial/policy/mode/band key in I3 CSV: %s',s);
    refIndex=zeros(numel(trialIDs),3,4,2);
    refLinear=sub2ind(size(refIndex),iID,iP,iM,iB);
    assert(numel(unique(refLinear))==height(T3), ...
        'Duplicate reference condition for %s.',s);
    refIndex(refLinear)=(1:height(T3)).';
    assert(all(refIndex(:)>0), ...
        'Missing original I3 condition(s) for %s.',s);
    for k=1:5
        r=T3(T3.Condition=="Adaptive" & T3.Mode=="Original" & ...
            T3.Band=="mu_8_13" & T3.HeldOutFold==k,:);
        assert(numel(r.OriginalTrialID)==sum(fold==k));
        [ok,jj]=ismember(double(r.OriginalTrialID),trialIDs);
        assert(all(ok) && all(fold(jj)==k) && all(double(r.Class)==class(jj)), ...
            'I3 held-out membership mismatch: %s fold %d',s,k);
    end

    h=sopen(fullfile(cfg.paths.IV2a,[s 'T.gdf']),'r');
    try
        fsHeader=double(h.SampleRate);
        ev=h.EVENT;
        [raw,h]=sread(h);
        sclose(h);
    catch ME
        try,sclose(h);catch,end
        rethrow(ME)
    end
    raw=double(raw);
    assert(fsHeader==fs0 && size(raw,2)>=22);
    typ=double(ev.TYP(:));pos=double(ev.POS(:));
    starts=sort(pos(typ==768));
    rejectPos=pos(typ==1023);
    assert(numel(starts)==288);

    Xlong=zeros(numel(trialIDs),7,2250);good=false(numel(trialIDs),1);
    issue=strings(numel(trialIDs),1);
    nearbyArtifactMarker=false(numel(trialIDs),1);
    maxReplay=0;
    offShort=-375:750;
    for i=1:numel(trialIDs)
        p=cueSamples(i); id=trialIDs(i);
        desiredCode=769+(class(i)==2);
        assert(any(pos==p & typ==desiredCode) && ...
            abs(p-starts(id)-500)<=2, ...
            'Original GDF cue alignment mismatch: %s ID %d',s,id);
        oldSeg=raw(p+offShort,cfg.commonIndexIV2a);
        refSeg=squeeze(old.X(ii(i),:,:)).';
        assert(all(isfinite(oldSeg(:))));
        mismatch=max(abs(oldSeg(:)-refSeg(:)));
        maxReplay=max(maxReplay,mismatch);
        assert(mismatch<1e-7, 'I1 replay mismatch: %s ID %d',s,id);
        extendedSamples=p+longOff;
        % Log nearby rejected-trial event markers. Do not silently delete
        % additional finite trials; users can audit this sensitivity.
        nearbyArtifactMarker(i)=any(rejectPos>=extendedSamples(1) & ...
            rejectPos<=extendedSamples(end));
        if extendedSamples(1)<1 || extendedSamples(end)>size(raw,1)
            issue(i)="outside GDF recording"; continue;
        end
        context=raw(extendedSamples,cfg.commonIndexIV2a);
        if any(~isfinite(context(:)))
            issue(i)="nonfinite surrounding EEG"; continue;
        end
        Xlong(i,:,:)=context.'; good(i)=true;
    end
    Q=table(repmat(subj,numel(trialIDs),1),trialIDs,class,fold,good, ...
        nearbyArtifactMarker,issue, ...
        'VariableNames',{'Subject','OriginalTrialID','Class','HeldOutFold', ...
        'ContextAccepted','NearbyArtifactMarker','ExclusionReason'});
    exclusionResults=[exclusionResults;Q]; %#ok<AGROW>
    n=sum(good);nAll=numel(good);
    fprintf('I3 retained=%d; valid 9s surrounding context=%d; excluded=%d\n', ...
        nAll,n,nAll-n);
    fprintf('Valid context trials with nearby artifact markers: %d\n', ...
        sum(nearbyArtifactMarker & good));
    if n>0
        fprintf('Matched subset: left=%d, right=%d; max I1 replay diff=%.3g\n', ...
            sum(class(good)==1),sum(class(good)==2),maxReplay);
    end
    % Do NOT silently replace invalid surrounding samples. A subject with
    % too few matched trials is retained in the QC but cannot be interpreted.
    assert(n>=40 && sum(class(good)==1)>=15 && sum(class(good)==2)>=15, ...
        'Too few valid matched long-context trials for %s: STOP.',s);

    X=Xlong(good,:,:);ids=trialIDs(good);cls=class(good);fds=fold(good);
    clear Xlong raw;
    % Mirror H preprocessing operations, but apply to 9s GDF CONTEXT
    % rather than to isolated 5s epochs. This is intentionally a CONTROL.
    X=X-mean(X,3);
    X=I4_resampleEpochs(X,250,100,900);
    X=I4_filterTensor(X,100,[4 40]);
    X=X-mean(X,3);
    assert(all(isfinite(X(:))));

    resultRows=cell(0,18);
    for k=1:5
        foldSel=find(fds==k);
        if isempty(foldSel),continue;end
        xTest=X(foldSel,:,:);
        refBase=cell(1,2);refPost=cell(1,2);
        for ib=1:2
            [refBase{ib},refPost{ib}]=I4_power(xTest,100,bandHz(ib,:),bMask,pMask);
        end
        for ic=1:3
            pol=policies(ic);
            bc=B3(B3.HeldOutFold==k & B3.Condition==pol,:);
            assert(height(bc)==1,'Boundary not unique: %s fold %d %s',s,k,pol);
            boundary=double(bc.BoundaryHz);
            if ic==2,assert(abs(boundary-13)<1e-8);
            elseif ic==3,assert(abs(boundary-18)<1e-8);
            else,assert(boundary>4 && boundary<40);end
            b=[0 boundary 40 50];
            mm=I4_filterBank(xTest,100,b);
            assert(size(mm,4)==3);
            for ib=1:2
                for im=1:4
                    if im==1
                        base=refBase{ib};post=refPost{ib};
                    else
                        [base,post]=I4_power(mm(:,:,:,im-1),100, ...
                            bandHz(ib,:),bMask,pMask);
                    end
                    db=10*log10((post+eps)./(base+eps));
                    powerRatio=post./(refPost{ib}+eps);
                    for j=1:numel(foldSel)
                        if cls(foldSel(j))==1,contrast=db(j,5)-db(j,3);
                        else,contrast=db(j,3)-db(j,5);end
                        trialId=ids(foldSel(j));
                        [keyOK,keyPos]=ismember(trialId,trialIDs);
                        assert(keyOK,'Matched trial absent from I3 reference');
                        reference=T3(refIndex(keyPos,ic,im,ib),:);
                        assert(reference.HeldOutFold==k && ...
                            reference.OriginalTrialID==trialId && ...
                            reference.Class==cls(foldSel(j)), ...
                            'Reference I3 held-out row unavailable or ambiguous.');
                        assert(abs(double(reference.BoundaryHz)-boundary)<1e-8);
                        originalContrast=double(reference.ContraMinusIpsi_dB);
                        resultRows(end+1,:)={subj,trialId,cls(foldSel(j)),k, ...
                            pol,modes(im),bands(ib),boundary, ...
                            originalContrast,contrast,contrast-originalContrast, ...
                            double(reference.C3ERD_dB),db(j,3), ...
                            double(reference.C4ERD_dB),db(j,5), ...
                            powerRatio(j,3),powerRatio(j,5), ...
                            0.5*(powerRatio(j,3)+powerRatio(j,5))}; %#ok<AGROW>
                    end
                end
            end
        end
        fprintf('%s fold %d/5: %d matched held-out trials; boundaries frozen\n', ...
            s,k,numel(foldSel));
    end
    T4=cell2table(resultRows,'VariableNames', ...
        {'Subject','OriginalTrialID','Class','HeldOutFold','Condition', ...
        'Mode','Band','BoundaryHz','I3EpochContrast_dB', ...
        'LongContextContrast_dB','LongMinusEpochContrast_dB', ...
        'I3EpochC3ERD_dB','LongC3ERD_dB', ...
        'I3EpochC4ERD_dB','LongC4ERD_dB', ...
        'C3LongModeToRawPowerRatio','C4LongModeToRawPowerRatio', ...
        'MeanLongModeToRawPowerRatio'});
    assert(height(T4)==24*n && all(isfinite(T4.LongContextContrast_dB)) && ...
        numel(unique(T4.OriginalTrialID))==n, ...
        'I4 trial output invalid for %s.',s);
    % For BOTH processing contexts, the raw signal is policy-independent.
    for ib=1:2
        tmp=T4(T4.Mode=="Original" & T4.Band==bands(ib),:);
        aa=tmp(tmp.Condition=="Adaptive",:);
        for ip=2:3
            bb=tmp(tmp.Condition==policies(ip),:);
            [foundMap,mapping]=ismember(aa.OriginalTrialID,bb.OriginalTrialID);
            assert(all(foundMap) && max(abs(aa.LongContextContrast_dB- ...
                bb.LongContextContrast_dB(mapping)))<1e-9, ...
                'Raw long-context reference is not policy-independent.');
        end
    end
    subjectTable=I4_summariseSubject(T4,subj,policies,modes,bands);
    qRow=table(subj,nAll,n,nAll-n,sum(cls==1),sum(cls==2), ...
        sum(nearbyArtifactMarker & good),maxReplay,height(T4), ...
        'VariableNames',{'Subject','I3Retained','I4ContextRetained', ...
        'MissingExtendedContext','I4Left','I4Right', ...
        'RetainedNearArtifactMarkers','MaxI1RawReplayMismatch','I4TrialRows'});
    qcResults=[qcResults;qRow]; %#ok<AGROW>
    subjectResults=[subjectResults;subjectTable]; %#ok<AGROW>
    trialResults=[trialResults;T4]; %#ok<AGROW>
    % Save participant results immediately, including if a later GDF fails.
    subjOut=fullfile(out,s);
    if ~isfolder(subjOut),mkdir(subjOut);end
    writetable(T4,fullfile(subjOut,[s '_I4_MATCHED_TRIALS.csv']));
    writetable(Q,fullfile(subjOut,[s '_I4_CONTEXT_QC.csv']));
    writetable(subjectTable,fullfile(subjOut,[s '_I4_SUBJECT_SUMMARY.csv']));
    writetable(qcResults,fullfile(out,'I4_QC.csv'));
    fprintf('%s: saved %d matched trial measurements.\n',s,height(T4));
    clear X T4;
end

writetable(trialResults,fullfile(out,'I4_MATCHED_TRIAL_COMPARISONS.csv'));
writetable(subjectResults,fullfile(out,'I4_SUBJECT_CONTEXT_SUMMARY.csv'));
writetable(qcResults,fullfile(out,'I4_QC.csv'));
writetable(exclusionResults,fullfile(out,'I4_CONTEXT_RETENTION.csv'));

% Group-level exploratory summaries: PARTICIPANTS, not trial counts,
% are the independent units. No multiple testing claims here.
if height(qcResults)>1
    G=I4_groupSummary(subjectResults,policies,modes,bands);
    writetable(G,fullfile(out,'I4_GROUP_CONTEXT_SUMMARY.csv'));
else
    G=table();
end
fid=fopen(fullfile(out,'I4_METHOD_README.txt'),'w');assert(fid>0);
fprintf(fid, ['I4: matched-trial sensitivity of the ORIGINAL I3 5s epoch-wise method\n' ...
    'versus 9s recording-context processing from the original continuous GDF.\n' ...
    'This is not literal whole-recording filtering and it does not prove\n' ...
    'absence of acausal temporal smearing.\n' ...
    'Frozen I3 folds and adaptive/fixed boundaries; 0 label-dependent refits.\n' ...
    'I3 epoch [-1.5,+3.5), I4 surrounding context [-3.5,+5.5).\n' ...
    'Both evaluate baseline [-0.75,-0.25), task [0.5,2.5), mu 8-13, beta 13-30 Hz.\n' ...
    'I4: raw demean, per-context polyphase resampling 250 to 100Hz,\n' ...
    'zero-phase Butterworth 4-40Hz, demean; original TS-GC-EWD frozen\n' ...
    'smooth FFT masks on 9s; then zero-phase band filters on FULL 9s.\n' ...
    'I3 reference CSV is subset to exactly the same trials as I4.\n' ...
    'Context losses and matched class counts are documented, never imputed.\n' ...
    'Mode-band dB ratios with <1%% measured band power are not interpreted.\n' ...
    'Nearby GDF artifact markers within 9s are counted in QC (not excluded).\n' ...
    'Sensitivity comparisons are exploratory/correlated, not independent tests.\n']);
fclose(fid);

fprintf('\n===== EXPERIMENT I4 %s COMPLETE =====\n',upper(runMode));
disp(qcResults);
if ~isempty(G)
    fprintf('Group right-hand beta preservation sensitivity:\n');
    disp(G(G.Band=="beta_13_30" & G.Class==2 & ...
        G.Mode=="Mode2",{'Condition','NSubjects', ...
        'MeanEpochContrast_dB','MeanLongContrast_dB', ...
        'MeanLongMinusEpoch_dB'}));
end
fprintf('Output: %s\n',out);
fprintf('Upload I4_QC.csv, I4_SUBJECT_CONTEXT_SUMMARY.csv, ');
fprintf('I4_MATCHED_TRIAL_COMPARISONS.csv.\n');
end

function X=I4_resampleEpochs(X,srcFs,dstFs,outN)
[p,q]=rat(dstFs/srcFs,1e-10);
[n,c,~]=size(X);Z=zeros(n,c,outN);
for i=1:n
    Yi=resample(squeeze(X(i,:,:)).',p,q);
    assert(size(Yi,1)==outN && size(Yi,2)==c,'Resample dimensions changed.');
    Z(i,:,:)=Yi.';
end
X=Z;
end

function Y=I4_filterTensor(X,fs,bhz)
[n,c,nT]=size(X);
assert(nT>200 && bhz(2)<fs/2);
[b,a]=butter(4,bhz/(fs/2),'bandpass');
F=reshape(permute(X,[3 2 1]),nT,[]);
F=filtfilt(b,a,F);
Y=permute(reshape(F,nT,c,n),[3 2 1]);
assert(all(isfinite(Y(:))));
end

function [base,post]=I4_power(X,fs,bhz,bMask,pMask)
Y=I4_filterTensor(X,fs,bhz);
base=mean(Y(:,:,bMask).^2,3);post=mean(Y(:,:,pMask).^2,3);
assert(all(isfinite(base(:))) && all(isfinite(post(:))) && ...
    all(base(:)>=0) && all(post(:)>=0));
end

function modes=I4_filterBank(X,fs,b)
% Strict replication of I3 applyTSGCEWDFilterBank/buildTightFilters.
[n,c,nT]=size(X); assert(numel(b)==4 && b(end)==fs/2);
f=(0:nT-1)*fs/nT;fSym=min(f,fs-f);
K=numel(b)-1;U=zeros(K,numel(fSym));tau=1.50;
for k=1:K
    if k==1,L=ones(1,numel(fSym));else,L=I4_rise(fSym,b(k),tau);end
    if k==K,R=ones(1,numel(fSym));else,R=I4_fall(fSym,b(k+1),tau);end
    U(k,:)=L.*R;
end
H=U./sqrt(sum(U.^2,1)+eps);
H(:,fSym<0 | fSym>fs/2)=0;
F=fft(X,[],3);modes=zeros(n,c,nT,K);
for k=1:K
    modes(:,:,:,k)=real(ifft(F.*reshape(H(k,:),1,1,nT),[],3));
end
assert(all(isfinite(modes(:))));
end
function y=I4_rise(f,c,tau)
y=zeros(size(f));y(f>=c+tau)=1;
idx=f>c-tau & f<c+tau;u=(f(idx)-(c-tau))/(2*tau);
y(idx)=0.5-0.5*cos(pi*u);
end
function y=I4_fall(f,c,tau)
y=ones(size(f));y(f>=c+tau)=0;
idx=f>c-tau & f<c+tau;u=(f(idx)-(c-tau))/(2*tau);
y(idx)=0.5+0.5*cos(pi*u);
end

function U=I4_summariseSubject(T,subj,policies,modes,bands)
rr=cell(0,13);
for c=1:3
 for m=1:4
  for ib=1:2
   for cls=1:2
    D=T(T.Condition==policies(c) & T.Mode==modes(m) & ...
        T.Band==bands(ib) & T.Class==cls,:);
    assert(~isempty(D),'I4 missing group: %s',char(subj));
    ep=mean(D.I3EpochContrast_dB);lo=mean(D.LongContextContrast_dB);
    rr(end+1,:)={subj,policies(c),modes(m),bands(ib),cls,height(D), ...
        ep,lo,lo-ep,mean(abs(D.LongMinusEpochContrast_dB)), ...
        mean(D.MeanLongModeToRawPowerRatio), ...
        mean(D.MeanLongModeToRawPowerRatio>=0.01), ...
        mean(D.MeanLongModeToRawPowerRatio>=0.001)}; %#ok<AGROW>
   end
  end
 end
end
U=cell2table(rr,'VariableNames',{'Subject','Condition','Mode','Band', ...
    'Class','NMatchedTrials','MeanEpochContrast_dB','MeanLongContrast_dB', ...
    'MeanLongMinusEpoch_dB','MeanAbsTrialContrastShift_dB', ...
    'MeanLongModeToRawPowerRatio','FractionTrialsAtLeast1Percent', ...
    'FractionTrialsAtLeast0_1Percent'});
end

function G=I4_groupSummary(U,policies,modes,bands)
rr=cell(0,11);
for ic=1:3
 for im=1:4
  for ib=1:2
   for cls=1:2
    D=U(U.Condition==policies(ic) & U.Mode==modes(im) & ...
        U.Band==bands(ib) & U.Class==cls,:);
    assert(height(D)==numel(unique(U.Subject)));
    e=D.MeanEpochContrast_dB;l=D.MeanLongContrast_dB;
    shift=l-e;n=numel(shift);
    mu=mean(shift);sd=std(shift);
    % In full run n=9; use the exact t_8 quantile. Avoid a Stats
    % Toolbox dependency for a simple descriptive sensitivity CI.
    assert(n==9,'Full group analysis expects nine participants.');
    sem=sd/sqrt(n);q=2.306004135204;
    rr(end+1,:)={policies(ic),modes(im),bands(ib),cls,n, ...
        mean(e),mean(l),mu,mu-q*sem,mu+q*sem, ...
        mean(D.MeanLongModeToRawPowerRatio)}; %#ok<AGROW>
   end
  end
 end
end
G=cell2table(rr,'VariableNames',{'Condition','Mode','Band','Class', ...
    'NSubjects','MeanEpochContrast_dB','MeanLongContrast_dB', ...
    'MeanLongMinusEpoch_dB','ShiftCI95Low_dB','ShiftCI95High_dB', ...
    'MeanLongModeToRawPowerRatio'});
end

function outputDir=RUN_JNE_R01(mode)
% Reviewer revision R01: independent synthetic assessment and configuration bridge.
% Pilot: exercises all code paths, NOT publication evidence.
% Full: fixed seeds/cases; no selection of settings based on results.
% Run from the extracted package folder:
%   RUN_JNE_R01('pilot')
%   RUN_JNE_R01('full')
if nargin<1,mode='pilot';end
mode=lower(char(mode));
assert(ismember(mode,{'pilot','full'}),'Use pilot or full.');
packageDir=fileparts(mfilename('fullpath'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(packageDir);
addpath(packageDir,'-begin');
% MEMD and MVMD belong to other authors and are not supplied. They are looked for in this folder and in
% matlab/third_party. Without them, only the methods of this repository are run.
third=fullfile(fileparts(fileparts(packageDir)),'third_party');
if ~isfolder(third),third=fullfile(fileparts(fileparts(fileparts(packageDir))),'third_party');end
if isfolder(third),addpath(third,'-end');end
hasExternal=~isempty(which('memd')) && ~isempty(which('MVMD_new'));
p0=R01_LEGACY_ENGINE('params');
cfg=EXPERIMENT_B_CONFIG();
assert(cfg.fs==100 && numel(cfg.commonChannels)==7);
assert(isequal(cfg.epochSec,[0.5 3.5]));
assert(isequal([p0.powerExp p0.coherenceExp p0.stabilityExp],...
    [cfg.alphaPower cfg.betaCoherence cfg.gammaStability]));
if strcmp(mode,'pilot')
    nativeCases=[1 4]; seeds=101; held=[1]; bridgeSeeds=201;
else
    nativeCases=1:8; seeds=101:110; held=[1 10 20]; bridgeSeeds=201:210;
end
stamp=datestr(now,'yyyymmdd_HHMMSS');
outputDir=fullfile(packageDir,['R01_' upper(mode) '_' stamp]);
assert(~isfolder(outputDir),'Output folder already exists. Run again later.');
mkdir(outputDir);
diary(fullfile(outputDir,'RUN_LOG.txt')); logCleanup=onCleanup(@()diary('off'));
save(fullfile(outputDir,'LOCKED_CONFIG.mat'),'p0','cfg','mode','nativeCases','seeds','held','bridgeSeeds');
writetable(table(string(version),string(computer),string(mode),'VariableNames',...
    {'MATLABVersion','Platform','RunMode'}),fullfile(outputDir,'ENVIRONMENT.csv'));
native=table(); bridge=table(); sensitivity=table();
methods={'TS-GC-EWD','MEWT-like','MEMD-full','MVMD-autoK','MVMD-oracleK','MVMD-Ksweep-unsupervised'};
if ~hasExternal
    methods=methods(1:2);
    fprintf('MEMD and MVMD were not found (see matlab/third_party/README.md): running %s only.\n',strjoin(methods,' and '));
end
ext=struct('hasMEMD',hasExternal,'hasMVMD',hasExternal);
p=p0;p.numTrials=60;
fprintf('R01 %s; native: %d cases x %d seeds x %d held-out trials.\n',mode,numel(nativeCases),numel(seeds),numel(held));
for e=nativeCases
    for s=seeds
        dat=R01_LEGACY_ENGINE('generate',e,s,p);
        Xtr=dat.X(1:40,:,:);Xte=dat.X(41:60,:,:);
        S=permute(dat.trueModesScaled(:,:,:,41:60),[4 1 3 2]);
        assert(size(Xtr,1)==40 && size(Xte,1)==20);
        tr=struct('X',Xtr,'trueK',dat.trueK); % true K accessed only by named oracle
        for jj=held
            test=reshape(Xte(jj,:,:),size(Xte,2),size(Xte,3));
            target=S(jj,:,:,:);
            scoreData=dat;
            scoreData.X=Xte(jj,:,:);
            scoreData.trueModes=dat.trueModes(:,:,:,40+jj);
            for k=1:dat.trueK
                tmp=reshape(scoreData.trueModes(:,k,:),size(Xte,2),size(Xte,3));
                q=sqrt(mean(tmp.^2,1));scoreData.trueJIA(k,:)=q/(max(q)+eps);
            end
            for m=1:numel(methods)
                r=newRow("Native",string(dat.name),s,jj,string(methods{m}),"Baseline",dat.trueK);
                r.AlphaPower=p.powerExp;r.BetaConcentration=p.coherenceExp;r.GammaStability=p.stabilityExp;
                r.TrainN=40;r.TestN=1;r.OracleTruthUsed=strcmp(methods{m},'MVMD-oracleK');
                r.BoundaryReference="Historical nominal boundary; external methods derive boundaries from centres";
                try
                    rng(700000+e*1000+s*10+jj,'twister');
                    tt=tic;
                    out=R01_LEGACY_ENGINE('compare',methods{m},tr,test,p,ext);
                    r.ComputeSeconds=toc(tt);
                    assert(out.Success && all(isfinite(out.SignalModes(:))),'Comparator failed');
                    K=size(out.SignalModes,1);
                    assert(K==out.EstimatedK_signal,'Signal-mode count mismatch');
                    Y=reshape(permute(out.SignalModes,[2 3 1]),1,size(Xte,2),size(Xte,3),K);
                    b=out.BoundariesHz(:)';
                    r=populate(r,Y,target,K,b,dat.trueBoundariesHz(2:end-2),[]);
                    r.BoundarySource=string(out.BoundarySource);
                    r.AnchorHz=vec(out.PeakAnchorsHz);
                    r.Fallback=double(out.FallbackUsed);
                    % Historical metrics retained separately for comparison with archived results.
                    try
                        met=R01_LEGACY_ENGINE('metrics',scoreData,out,p);
                        r.LegacyIFRMSE=met.IF_RMSE_Hz;
                        r.LegacySpectralLeakage=met.SpectralLeakage;
                        r.LegacyModeMixing=met.ModeMixingIndex;
                        r.LegacyMatchedCorr=met.MatchedModeCorr;
                    catch ME
                        r.MetricWarning=string(ME.message);
                    end
                    if strcmp(methods{m},'TS-GC-EWD')||strcmp(methods{m},'MEWT-like')
                        H=R01_LEGACY_ENGINE('filters',b,p.fs,size(Xte,3));
                        r=populate(r,Y,target,K,b,dat.trueBoundariesHz(2:end-2),H);
                        r.FrameError=frameError(Xte(jj,:,:),H);
                    end
                    r.Success=true;
                catch ME
                    r.ErrorMessage=string(ME.message);
                end
                native=appendRow(native,r);
            end
        end
        % Original synthetic learner sensitivity, independent test trials.
        variants=variantList();
        for v=1:size(variants,1)
            pv=p;
            pv.powerExp=p.powerExp*variants{v,2};
            pv.coherenceExp=p.coherenceExp*variants{v,3};
            pv.stabilityExp=p.stabilityExp*variants{v,4};
            r=newRow("NativeSensitivity",string(dat.name),s,0,"LegacySynthetic",string(variants{v,1}),dat.trueK);
            r=runShared(r,Xtr,Xte,S,pv,[],dat.trueBoundariesHz(2:end-2),"LegacySynthetic");
            sensitivity=appendRow(sensitivity,r);
        end
        checkpoint(native,fullfile(outputDir,'NATIVE_TRIAL_RESULTS.csv'));
        checkpoint(sensitivity,fullfile(outputDir,'SENSITIVITY_RESULTS.csv'));
        fprintf('Native case %d seed %d complete; failures retained.\n',e,s);
    end
end
% B: one geometry, identical train/test arrays for both learners and controls.
cases=bridgeCases();
assert(numel(cases)==12);
fprintf('Bridge: %d cases x %d seeds.\n',numel(cases),numel(bridgeSeeds));
for ci=1:numel(cases)
    cs=cases(ci);
    for s=bridgeSeeds
        [X,S,centres,meta]=generateBridge(cs,s,cfg.fs,300,7,60);
        Xtr=X(1:40,:,:);Xte=X(41:60,:,:);Struth=S(41:60,:,:,:);
        nominal=(centres(1:end-1)+centres(2:end))/2;
        lp=p0;lp.fs=cfg.fs;lp.numChannels=7;lp.durationSec=3;lp.numTrials=40;
        % Two legacy arms: original cutoff (45 Hz), and common cutoff (40 Hz).
        lp40=lp;lp40.analysisBandHz=cfg.evidenceBandHz;lp40.residualCutoffHz=cfg.residualCutoffHz;
        base=newRow("Bridge",cs.Name,s,0,"", "Baseline",numel(centres));
        base.JitterSD=cs.Jitter;base.NominalSNR=cs.SNR;
        base.ActualSNR=meta.ActualSNR;
        r=runShared(setMethod(base,"LegacySynthetic45"),Xtr,Xte,Struth,lp,[],nominal,"LegacySynthetic");
        bridge=appendRow(bridge,r);
        r=runShared(setMethod(base,"LegacySynthetic40"),Xtr,Xte,Struth,lp40,[],nominal,"LegacySynthetic");
        bridge=appendRow(bridge,r);
        [r,model]=runShared(setMethod(base,"FrozenEEGLearner40"),Xtr,Xte,Struth,[],cfg,nominal,"EEG");
        bridge=appendRow(bridge,r);
        controls=["UniformSameK","PSDQuantileSameK","Fixed13Hz","Fixed18Hz"];
        for m=controls
            rc=setMethod(base,m);rc.TrainN=40;rc.TestN=20;
            rc.BoundaryReference="Nominal source-centre midpoint; conditional on correct K";
            try
                tt=tic;
                switch m
                    case "UniformSameK"
                        assert(~isempty(model),'Adaptive K unavailable');
                        b=D_FROZEN_C1_ENGINE('uniform',model.Ksignal,cfg.fs,cfg.residualCutoffHz);
                        rc.Fallback=NaN;rc.InheritedK=true;
                    case "PSDQuantileSameK"
                        assert(~isempty(model),'Adaptive K unavailable');
                        [b,fb]=D_FROZEN_C1_ENGINE('psd',Xtr,cfg.fs,model.Ksignal,cfg);
                        rc.Fallback=double(fb);rc.InheritedK=true;
                    case "Fixed13Hz"
                        b=[0 13 cfg.residualCutoffHz cfg.fs/2];
                    case "Fixed18Hz"
                        b=[0 18 cfg.residualCutoffHz cfg.fs/2];
                end
                H=eegh(b,cfg.fs,size(Xte,3),cfg);
                Y=applyMasks(Xte,H);
                rc=populate(rc,Y(:,:,:,1:end-1),Struth,numel(b)-2,b,nominal,H);
                rc.FrameError=frameError(Xte,H);
                rc.ComputeSeconds=toc(tt);rc.Success=true;
                rc.BoundarySource=m;
            catch ME
                rc.ErrorMessage=string(ME.message);
            end
            bridge=appendRow(bridge,rc);
        end
        % 13 one-factor-at-a-time settings, both learners, exactly the same signals.
        % No setting is chosen from held-out scores. The baseline is the frozen paper setting.
        for v=1:size(variants,1)
            lv=lp40;ev=cfg;
            lv.powerExp=lp40.powerExp*variants{v,2};
            lv.coherenceExp=lp40.coherenceExp*variants{v,3};
            lv.stabilityExp=lp40.stabilityExp*variants{v,4};
            ev.alphaPower=cfg.alphaPower*variants{v,2};
            ev.betaCoherence=cfg.betaCoherence*variants{v,3};
            ev.gammaStability=cfg.gammaStability*variants{v,4};
            rs=base;rs.Block="BridgeSensitivity";rs.Variant=string(variants{v,1});
            r=runShared(setMethod(rs,"LegacySynthetic40"),Xtr,Xte,Struth,lv,[],nominal,"LegacySynthetic");
            sensitivity=appendRow(sensitivity,r);
            r=runShared(setMethod(rs,"FrozenEEGLearner40"),Xtr,Xte,Struth,[],ev,nominal,"EEG");
            sensitivity=appendRow(sensitivity,r);
        end
        checkpoint(bridge,fullfile(outputDir,'BRIDGE_CASE_RESULTS.csv'));
        checkpoint(sensitivity,fullfile(outputDir,'SENSITIVITY_RESULTS.csv'));
        fprintf('Bridge %s seed %d complete.\n',cs.Name,s);
    end
end
% Check each baseline sensitivity result against the corresponding bridge baseline.
bs=sensitivity(sensitivity.Block=="BridgeSensitivity" & sensitivity.Variant=="Baseline",:);
for i=1:height(bs)
    q=bridge(bridge.Scenario==bs.Scenario(i) & bridge.Seed==bs.Seed(i) & bridge.Method==bs.Method(i),:);
    assert(height(q)==1,'Baseline pair missing or duplicated');
    assert(q.Success==bs.Success(i),'Repeated baseline success differs');
    if q.Success
        assert(q.EstimatedK==bs.EstimatedK(i) && q.BoundariesHz==bs.BoundariesHz(i),'Repeated baseline changed');
        if isfinite(q.SourceCorrAll),assert(abs(q.SourceCorrAll-bs.SourceCorrAll(i))<1e-10);end
    end
end
expectedNative=numel(nativeCases)*numel(seeds)*numel(held)*numel(methods);
expectedBridge=numel(cases)*numel(bridgeSeeds)*7;
expectedSens=numel(nativeCases)*numel(seeds)*13+numel(cases)*numel(bridgeSeeds)*26;
assert(height(native)==expectedNative && height(bridge)==expectedBridge && height(sensitivity)==expectedSens);
% The native trial rows are reduced to scenario/seed/method before inference.
N=aggregateNative(native);
checkpoint(N,fullfile(outputDir,'NATIVE_SEED_RESULTS.csv'));
T=[N;bridge;sensitivity];
checkpoint(summaryRows(T),fullfile(outputDir,'DESCRIPTIVE_SUMMARY.csv'));
raw=[native;bridge;sensitivity];
checkpoint(raw(~raw.Success,:),fullfile(outputDir,'FAILED_CASES.csv'));
summaryText=fullfile(outputDir,'COMPLETION.txt');
fid=fopen(summaryText,'w');assert(fid>=0);
fprintf(fid,'Mode: %s\nNative trial rows: %d\nBridge rows: %d\nSensitivity rows: %d\nFailures (raw rows): %d\n',...
    mode,height(native),height(bridge),height(sensitivity),sum(~native.Success)+sum(~bridge.Success)+sum(~sensitivity.Success));
fclose(fid);
fprintf('Completed %s. Inspect FAILED_CASES and run log; no failures silently removed.\n%s\n',mode,outputDir);
end

function r=setMethod(r,m)
r.Method=m;
end

function r=newRow(block,scenario,seed,trial,method,variant,kt)
r=struct('Block',string(block),'Scenario',string(scenario),'Seed',seed,'Trial',trial,...
    'Method',string(method),'Variant',string(variant),'TrueK',kt,'TrainN',NaN,'TestN',NaN,...
    'AlphaPower',NaN,'BetaConcentration',NaN,'GammaStability',NaN,...
    'JitterSD',NaN,'NominalSNR',NaN,'ActualSNR',NaN,...
    'OracleTruthUsed',false,'InheritedK',false,'Success',false,...
    'EstimatedK',NaN,'ExactK',NaN,'AbsKError',NaN,'Fallback',NaN,...
    'SourceCorrAll',NaN,'SourceCorrMatchedOnly',NaN,'MatchedFraction',NaN,...
    'CrosstalkProxy',NaN,'SourceEnergyRetention',NaN,'BoundaryErrorHz',NaN,...
    'FrameError',NaN,'LegacyIFRMSE',NaN,'LegacySpectralLeakage',NaN,...
    'LegacyModeMixing',NaN,'LegacyMatchedCorr',NaN,'ComputeSeconds',NaN,...
    'BoundariesHz',"",'AnchorHz',"",'SourceCorrVector',"",'SourceAssignment',"",...
    'BoundaryReference',"",'BoundarySource',"",'ErrorMessage',"",'MetricWarning',"");
end

function [r,model]=runShared(r,Xtr,Xte,S,p,cfg,nominal,engine)
model=[];
r.TrainN=size(Xtr,1);r.TestN=size(Xte,1);
r.BoundaryReference="Nominal reference; error only if estimated and true K agree";
try
    tt=tic;
    if engine=="LegacySynthetic"
        r.AlphaPower=p.powerExp;r.BetaConcentration=p.coherenceExp;r.GammaStability=p.stabilityExp;
        model=R01_LEGACY_ENGINE('learn',Xtr,p);
        b=model.boundariesHz(:)';
        H=R01_LEGACY_ENGINE('filters',b,p.fs,size(Xte,3));
        r.BoundarySource="Legacy CS-PMD/SVMB";
    else
        r.AlphaPower=cfg.alphaPower;r.BetaConcentration=cfg.betaCoherence;r.GammaStability=cfg.gammaStability;
        model=D_FROZEN_C1_ENGINE('learn',Xtr,cfg.fs,cfg);
        b=model.boundariesHz(:)';
        H=eegh(b,cfg.fs,size(Xte,3),cfg);
        r.BoundarySource=string(model.boundarySource);
    end
    assert(all(diff(b)>0) && size(H,1)==model.Ksignal+1,'Unexpected partition');
    Y=applyMasks(Xte,H);
    r=populate(r,Y(:,:,:,1:end-1),S,model.Ksignal,b,nominal,H);
    r.FrameError=frameError(Xte,H);
    r.Fallback=double(model.fallbackUsed);
    r.AnchorHz=vec(model.peakAnchorsHz);
    r.ComputeSeconds=toc(tt);r.Success=true;
catch ME
    r.ErrorMessage=string(ME.message);
    model=[];
end
end

function H=eegh(b,fs,N,cfg)
f=(0:N-1)*fs/N;f=min(f,fs-f);
H=D_FROZEN_C1_ENGINE('filters',f,b,fs,cfg.transitionHz);
end

function Y=applyMasks(X,H)
assert(size(X,3)==size(H,2),'Filter geometry mismatch');
R=size(X,1);C=size(X,2);N=size(X,3);
F=fft(X,[],3);Y=zeros(R,C,N,size(H,1));
for k=1:size(H,1)
    Y(:,:,:,k)=real(ifft(F.*reshape(H(k,:),1,1,N),[],3));
end
assert(all(isfinite(Y(:))));
end

function err=frameError(X,H)
F=fft(X,[],3);
G=sum(H.^2,1);
Y=real(ifft(F.*reshape(G,1,1,[]),[],3));
err=norm(X(:)-Y(:))/(norm(X(:))+eps);
end

function r=populate(r,Y,S,K,b,nominal,H)
assert(size(Y,4)==K && size(S,4)==r.TrueK && ...
    size(Y,1)==size(S,1) && size(Y,2)==size(S,2) && size(Y,3)==size(S,3));
r.EstimatedK=K;r.ExactK=double(K==r.TrueK);r.AbsKError=abs(K-r.TrueK);
r.BoundariesHz=vec(b);
% External methods can have derived boundaries. Only compare equal counts.
inside=b(2:end-2); % [0 internal cutoff Nyquist]
if r.TrueK>=2 && K==r.TrueK && numel(inside)==numel(nominal)
    r.BoundaryErrorHz=mean(abs(inside(:)-nominal(:)));
end
if r.TrueK==0
    return % correlation/retention undefined under null, not treated as zero
end
kt=r.TrueK;A=zeros(kt,K);
for i=1:kt
    x=reshape(S(:,:,:,i),[],1);x=x-mean(x);
    for j=1:K
        y=reshape(Y(:,:,:,j),[],1);y=y-mean(y);
        A(i,j)=min(1,abs(x'*y)/(norm(x)*norm(y)+eps));
    end
end
% Handle the single-source case explicitly. MATLAB vector indexing can
% return a row even when the linear indices are a column; implicit
% expansion in the generic assignment loop must not change score shape.
assert(K>=1,'No estimated signal modes available for matching');
if kt==1
    [~,assignment]=max(A,[],2);
else
    n=max(kt,K);Ap=[A zeros(kt,n-K)];cmb=nchoosek(1:n,kt);pr=perms(1:kt);
    best=-Inf;assignment=zeros(1,kt);
    for k=1:size(pr,1)
        cand=cmb(:,pr(k,:));v=zeros(size(cand,1),1);
        for i=1:kt
            idx=sub2ind(size(Ap),repmat(i,size(cand,1),1),cand(:,i));
            scores=Ap(idx);
            v=v+scores(:);
        end
        [val,ix]=max(v);
        if val>best,best=val;assignment=cand(ix,:);end
    end
end
assert(numel(assignment)==kt && numel(unique(assignment))==kt, ...
    'Invalid source assignment dimensions or duplicate assignment');
vals=zeros(1,kt);cross=ones(1,kt);retain=zeros(1,kt);
matched=assignment<=K;
for i=1:kt
    j=assignment(i);
    if ~matched(i),continue;end
    vals(i)=A(i,j);
    cross(i)=sum(A(setdiff(1:kt,i),j).^2)/(sum(A(:,j).^2)+eps);
    if ~isempty(H)
        P=abs(fft(S(:,:,:,i),[],3)).^2;
        h2=reshape(H(j,:).^2,1,1,[]);
        retain(i)=sum(P.*h2,'all')/(sum(P,'all')+eps);
    end
end
r.SourceCorrAll=mean(vals);r.MatchedFraction=mean(matched);
if any(matched),r.SourceCorrMatchedOnly=mean(vals(matched));end
r.CrosstalkProxy=mean(cross);
if ~isempty(H),r.SourceEnergyRetention=mean(retain);end
assignment(~matched)=0;r.SourceCorrVector=vec(vals);r.SourceAssignment=vec(assignment);
end

function V=variantList()
V={'Baseline',1,1,1};
f=[.5 .75 1.25 1.5];names={'Power','Concentration','Stability'};
for j=1:3
    for x=f
        q=ones(1,3);q(j)=x;
        V(end+1,:)={sprintf('%s_x%.2f',names{j},x),q(1),q(2),q(3)}; %#ok<AGROW>
    end
end
end

function cs=bridgeCases()
% Scenario parameters locked before observing results. Null is colored noise only.
names=["NullColored","OneMu","TwoStable","TwoJitter05","TwoJitter10","TwoJitter20",...
    "TwoClose","ThreeStable","FourStable","RegionalThree","TwoLowSNR","TwoUnstableNuisance"];
C={[],10,[10 22],[10 22],[10 22],[10 22],[10 13],[8 18 30],...
    [7 13 23 33],[9 20 30],[10 22],[10 22]};
j=[0 0 0 .5 1 2 .5 0 .5 1 .5 .5];
snr=[NaN 10 10 10 10 10 10 10 10 10 -5 5];
for i=1:numel(names)
    cs(i)=struct('Name',names(i),'Centres',C{i},'Jitter',j(i),'SNR',snr(i),...
        'Regional',i==10,'Nuisance',i==12); %#ok<AGROW>
end
end

function [X,S,centres,meta]=generateBridge(cs,seed,fs,N,C,R)
% New independent-realisation generator. Same mixing within a virtual subject;
% train/test phases, noise, trial frequencies and amplitudes independently drawn.
% Standardized mixture and truth share the SAME channel/trial scale.
rng(seed,'twister');
centres=cs.Centres;K=numel(centres);t=(0:N-1)/fs;
X=zeros(R,C,N);S=zeros(R,C,N,K);
gain=0.5+rand(C,K);phase=2*pi*rand(C,K);
if cs.Regional
    gain(:,1)=gain(:,1).*[1;1;1;.2;.2;.2;.2];
    gain(:,2)=gain(:,2).*[.2;.2;.2;1;1;1;.2];
    gain(:,3)=gain(:,3).*[.2;1;.2;.2;1;.2;1];
end
[bb,aa]=butter(4,[4 40]/(fs/2),'bandpass');
sigE=0;noiseE=0;
for r=1:R
    sources=zeros(C,N,K);
    for k=1:K
        off=max(-3*cs.Jitter,min(3*cs.Jitter,cs.Jitter*randn));
        f0=max(4.5,min(38,centres(k)+off));
        inst=f0+.3*sin(2*pi*.5*t+2*pi*rand);
        ph=2*pi*cumsum(inst)/fs+2*pi*rand;
        amp=(.7+.6*rand)*(1+.2*sin(2*pi*.7*t+2*pi*rand));
        for c=1:C
            y=gain(c,k)*(0.9+.2*rand)*amp.*cos(ph+phase(c,k)+.08*randn);
            sources(c,:,k)=filtfilt(bb,aa,y);
        end
    end
    if K>0,clean=sum(sources,3);else,clean=zeros(C,N);end
    noise=zeros(C,N);
    ff=(0:N-1)*fs/N;ff=min(ff,fs-ff);
    h=(max(ff,1)).^(-.5);h(1)=0;
    for c=1:C
        w=real(ifft(fft(randn(1,N)).*h));
        noise(c,:)=filtfilt(bb,aa,w);
    end
    if K>0
        noise=noise*(norm(clean(:))/(norm(noise(:))+eps))*10^(-cs.SNR/20);
    end
    if cs.Nuisance
        % Transient, incoherent high-power narrowband interference, not target truth.
        for c=1:C
            f0=6+28*rand;
            n=1.2*cos(2*pi*f0*t+2*pi*rand).*exp(-((t-(.5+2*rand))/.25).^2);
            noise(c,:)=noise(c,:)+filtfilt(bb,aa,n);
        end
    end
    sigE=sigE+sum(clean(:).^2);noiseE=noiseE+sum(noise(:).^2);
    mix=clean+noise;
    for c=1:C
        sc=std(mix(c,:))+eps;
        mix(c,:)=(mix(c,:)-mean(mix(c,:)))/sc;
        for k=1:K
            y=sources(c,:,k);sources(c,:,k)=(y-mean(y))/sc;
        end
    end
    X(r,:,:)=reshape(mix,1,C,N);
    if K>0,S(r,:,:,:)=reshape(sources,1,C,N,K);end
end
meta.ActualSNR=NaN;
if K>0,meta.ActualSNR=10*log10(sigE/(noiseE+eps));end
assert(all(isfinite(X(:)))&&all(isfinite(S(:))));
end

function T=appendRow(T,r)
Q=struct2table(r);
if isempty(T),T=Q;else,T=[T;Q];end
end
function checkpoint(T,file)
tmp=[file '.tmp'];writetable(T,tmp,'FileType','text','Delimiter',',');
% Some folders (cloud storage, virus scanner) refuse the move; the file is then copied.
[ok,msg]=movefile(tmp,file,'f');
if ~ok,[ok,msg2]=copyfile(tmp,file,'f');assert(ok,'%s %s',msg,msg2);delete(tmp);end
end
function t=vec(x)
t=string(sprintf('%.8g ',x));
end

function T=aggregateNative(A)
T=table();[g,~,~,~]=findgroups(A.Scenario,A.Seed,A.Method);
numvars={'EstimatedK','ExactK','AbsKError','Fallback','SourceCorrAll','SourceCorrMatchedOnly',...
    'MatchedFraction','CrosstalkProxy','SourceEnergyRetention','BoundaryErrorHz','FrameError',...
    'LegacyIFRMSE','LegacySpectralLeakage','LegacyModeMixing','LegacyMatchedCorr','ComputeSeconds'};
for k=1:max(g)
    q=A(g==k,:);r=q(1,:);r.Trial=0;r.TestN=height(q);
    r.Success=all(q.Success);
    for j=1:numel(numvars)
        name=numvars{j};x=q.(name);
        % Failed trial is not discarded silently: seed marked failed and metric undefined.
        if r.Success,r.(name)=mean(x,'omitnan');else,r.(name)=NaN;end
    end
    r.BoundariesHz="";r.AnchorHz="";r.SourceCorrVector="";r.SourceAssignment="";
    if ~r.Success,r.ErrorMessage="One or more trial rows failed; inspect native trial table";end
    if isempty(T),T=r;else,T=[T;r];end
end
end
function T=summaryRows(A)
[g,bl,sc,me,va]=findgroups(A.Block,A.Scenario,A.Method,A.Variant);
T=table(bl,sc,me,va,'VariableNames',{'Block','Scenario','Method','Variant'});
T.NSeeds=splitapply(@numel,A.Seed,g);
T.NSuccess=splitapply(@sum,double(A.Success),g);
T.NSeedsAllExactK=splitapply(@(x)sum(x==1),A.ExactK,g);
vars={'ExactK','AbsKError','Fallback','SourceCorrAll','MatchedFraction','CrosstalkProxy',...
    'SourceEnergyRetention','BoundaryErrorHz','LegacyIFRMSE','LegacySpectralLeakage','LegacyModeMixing'};
for j=1:numel(vars)
    x=A.(vars{j});x(~A.Success)=NaN;
    T.([vars{j} '_N'])=splitapply(@(y)sum(isfinite(y)),x,g);
    T.([vars{j} '_Mean'])=splitapply(@(y)mean(y,'omitnan'),x,g);
    T.([vars{j} '_SD'])=splitapply(@(y)std(y,'omitnan'),x,g);
    T.([vars{j} '_Median'])=splitapply(@(y)median(y,'omitnan'),x,g);
end
end

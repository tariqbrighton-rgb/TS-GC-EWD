function outputDir=RUN_JNE_R01W(mode)
% Supplementary R01 weight sensitivity, no tuning and no comparator re-execution.
% Reuses the corrected R01 generator, independent split, metrics and seeds.
if nargin<1,mode='pilot';end
mode=lower(char(mode));assert(ismember(mode,{'pilot','full'}),'Use pilot or full.');
packageDir=fileparts(mfilename('fullpath'));
old=pwd; clean=onCleanup(@()cd(old));cd(packageDir);addpath(packageDir,'-begin');
assert(strcmpi(which('R01W_LEGACY_ENGINE'),fullfile(packageDir,'R01W_LEGACY_ENGINE.m')));
assert(strcmpi(which('R01W_EEG_ENGINE'),fullfile(packageDir,'R01W_EEG_ENGINE.m')));
p0=R01W_LEGACY_ENGINE('params');cfg=EXPERIMENT_B_CONFIG();
assert(isequal([p0.powerExp p0.coherenceExp p0.stabilityExp],[.65 2.50 1.50]));
assert(isequal([cfg.alphaPower cfg.betaCoherence cfg.gammaStability],[.65 2.50 1.50]));
assert(cfg.fs==100 && numel(cfg.commonChannels)==7 && isequal(cfg.epochSec,[.5 3.5]));
legacySupport=[.45 .20 .20 .15]; eegSupport=[.50 .18 .18 .14];
valley=[.55 .20 .15 .10];gate=[.35 .35 .30];
VL=weightVariants(legacySupport,valley,[]);VE=weightVariants(eegSupport,valley,gate);
assert(numel(VL)==33 && numel(VE)==45);
if strcmp(mode,'pilot'),nativeCases=[1 4];seeds=101;bridgeSeeds=201;
else,nativeCases=1:8;seeds=101:110;bridgeSeeds=201:210;end
cases=bridgeCases();assert(numel(cases)==12);
archive=readtable(fullfile(packageDir,'R01_ARCHIVED_BASELINES.csv'),'TextType','string');
assert(height(archive)==320 && all(archive.Success==1),'Missing/invalid archived baseline reference');
outputDir=fullfile(packageDir,['R01W_' upper(mode) '_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(outputDir));mkdir(outputDir);
diary(fullfile(outputDir,'RUN_LOG.txt')); logCleanup=onCleanup(@()diary('off'));
save(fullfile(outputDir,'LOCKED_CONFIG.mat'),'p0','cfg','VL','VE','nativeCases','seeds','bridgeSeeds','cases','mode');
writetable(table(string(version),string(computer),string(mode),'VariableNames',{'MATLABVersion','Platform','RunMode'}),fullfile(outputDir,'ENVIRONMENT.csv'));
expected=numel(nativeCases)*numel(seeds)*numel(VL)+numel(cases)*numel(bridgeSeeds)*(numel(VL)+numel(VE));
expectedBaseline=numel(nativeCases)*numel(seeds)+2*numel(cases)*numel(bridgeSeeds);
T=table();B=table();p=p0;p.numTrials=60;
fprintf('R01W 1.0 | %s | %d evaluations, %d archived baseline checks.\n',mode,expected,expectedBaseline);
for ci=nativeCases
    for seed=seeds
        dat=R01W_LEGACY_ENGINE('generate',ci,seed,p);
        Xtr=dat.X(1:40,:,:);Xte=dat.X(41:60,:,:);
        S=permute(dat.trueModesScaled(:,:,:,41:60),[4 1 3 2]);
        nominal=dat.trueBoundariesHz(2:end-2);
        base=newRow("NativeSensitivity",string(dat.name),seed,0,"LegacySynthetic","Baseline",dat.trueK);
        [Q,A]=evaluateVariants(base,Xtr,Xte,S,nominal,p,[],VL,"LegacySynthetic",archive);
        T=joinRows(T,Q);B=joinRows(B,A);persist(T,B,outputDir);
        fprintf('Native scenario %d seed %d | %d/%d evaluations.\n',ci,seed,height(T),expected);
    end
end
for ci=1:numel(cases)
    cs=cases(ci);
    for seed=bridgeSeeds
        [X,S,centres,meta]=generateBridge(cs,seed,cfg.fs,300,7,60);
        Xtr=X(1:40,:,:);Xte=X(41:60,:,:);Struth=S(41:60,:,:,:);
        nominal=(centres(1:end-1)+centres(2:end))/2;
        lp=p0;lp.fs=cfg.fs;lp.numChannels=7;lp.durationSec=3;lp.numTrials=40;
        lp.analysisBandHz=cfg.evidenceBandHz;lp.residualCutoffHz=cfg.residualCutoffHz;
        base=newRow("BridgeSensitivity",cs.Name,seed,0,"LegacySynthetic40","Baseline",numel(centres));
        base.JitterSD=cs.Jitter;base.NominalSNR=cs.SNR;base.ActualSNR=meta.ActualSNR;
        [Q,A]=evaluateVariants(base,Xtr,Xte,Struth,nominal,lp,[],VL,"LegacySynthetic",archive);
        T=joinRows(T,Q);B=joinRows(B,A);
        base.Method="FrozenEEGLearner40";
        [Q,A]=evaluateVariants(base,Xtr,Xte,Struth,nominal,[],cfg,VE,"EEG",archive);
        T=joinRows(T,Q);B=joinRows(B,A);persist(T,B,outputDir);
        fprintf('Bridge %s seed %d | %d/%d evaluations.\n',cs.Name,seed,height(T),expected);
    end
end
assert(height(T)==expected && height(B)==expectedBaseline,'Unexpected result count');
assert(height(unique(T(:,{'Block','Scenario','Seed','Method','Variant'})))==height(T),'Duplicate records');
assert(all(B.BaselineMatch),'Archived baseline mismatch');
checkpoint(summaryRows(T),fullfile(outputDir,'DESCRIPTIVE_SUMMARY.csv'));
checkpoint(T(~T.Success,:),fullfile(outputDir,'FAILED_CASES.csv'));
fid=fopen(fullfile(outputDir,'COMPLETION.txt'),'w');assert(fid>=0);
fprintf(fid,'Mode: %s\nExpected evaluations: %d\nCompleted rows: %d\nSuccesses: %d\nFailures: %d\nArchived baseline matches: %d/%d\n',mode,expected,height(T),sum(T.Success),sum(~T.Success),sum(B.BaselineMatch),height(B));fclose(fid);
fprintf('R01W completed: %d/%d successes, %d/%d baseline checks.\n%s\n',sum(T.Success),height(T),sum(B.BaselineMatch),height(B),outputDir);
end

function V=weightVariants(s,v,g)
% Factor applies to one raw coefficient, then its own mixture is renormalised.
% Baseline literal values are NOT renormalised (identical floating arithmetic).
V=struct('Name',"Baseline",'Group',"Baseline",'Term',"None",'Factor',1,'Support',s,'Valley',v,'Gate',g);
terms={ ["Consensus","Power","Concentration","Stability"], ["Consensus","Power","Concentration","Stability"], ["Intercept","Concentration","Stability"]};
groups=["Support","Valley","Gate"];
for k=1:3
    raw={s,v,g};w=raw{k};
    for j=1:numel(w)
        for f=[.5 .75 1.25 1.5]
            x=V(1);x.Group=groups(k);x.Term=terms{k}(j);x.Factor=f;
            x.Name=groups(k)+"_"+terms{k}(j)+"_x"+string(sprintf('%.2f',f));
            q=w;q(j)=q(j)*f;q=q/sum(q);
            switch k,case 1,x.Support=q;case 2,x.Valley=q;case 3,x.Gate=q;end
            assert(all(q>=0)&&abs(sum(q)-1)<1e-12);
            V(end+1)=x; %#ok<AGROW>
        end
    end
end
assert(numel(unique([V.Name]))==numel(V));
end

function [T,B]=evaluateVariants(base,Xtr,Xte,S,nominal,p,cfg,V,engine,archive)
T=table();B=table();
assert(size(Xtr,1)==40 && size(Xte,1)==20);
for j=1:numel(V)
    w=V(j);r=base;r.Variant=w.Name;
    if engine=="LegacySynthetic"
        pc=p;pc.R01W_Support=w.Support;pc.R01W_Valley=w.Valley;
        r=runShared(r,Xtr,Xte,S,pc,[],nominal,engine);
    else
        ec=cfg;ec.R01W_Support=w.Support;ec.R01W_Valley=w.Valley;ec.R01W_Gate=w.Gate;
        r=runShared(r,Xtr,Xte,S,[],ec,nominal,engine);
    end
    r.WeightGroup=w.Group;r.WeightTerm=w.Term;r.RawFactor=w.Factor;
    r.SupportQ=w.Support(1);r.SupportP=w.Support(2);r.SupportC=w.Support(3);r.SupportS=w.Support(4);
    r.ValleyQ=w.Valley(1);r.ValleyP=w.Valley(2);r.ValleyC=w.Valley(3);r.ValleyS=w.Valley(4);
    r.GateIntercept=NaN;r.GateC=NaN;r.GateS=NaN;
    if ~isempty(w.Gate),r.GateIntercept=w.Gate(1);r.GateC=w.Gate(2);r.GateS=w.Gate(3);end
    if j==1
        a=archive(archive.Block==r.Block & archive.Scenario==r.Scenario & archive.Seed==r.Seed & archive.Method==r.Method,:);
        assert(height(a)==1,'Missing/duplicate historical case');
        bc=compareBaseline(r,a);B=struct2table(bc);
        % Stop immediately if a frozen baseline cannot be reproduced.
        if ~bc.BaselineMatch
            disp(B);disp(r.ErrorMessage);
            error('R01W:BaselineMismatch','Archived R01 baseline mismatch for %s / %s / %d',char(r.Method),char(r.Scenario),r.Seed);
        end
        reference=r;
    end
    r.DeltaSourceCorr=r.SourceCorrAll-reference.SourceCorrAll;
    r.DeltaExactK=r.ExactK-reference.ExactK;
    r.DeltaAbsKError=r.AbsKError-reference.AbsKError;
    r.DeltaFallback=r.Fallback-reference.Fallback;
    T=appendRow(T,r);
end
end

function b=compareBaseline(r,a)
b=struct('Block',r.Block,'Scenario',r.Scenario,'Seed',r.Seed,'Method',r.Method,...
    'Success',r.Success,'ArchivedK',a.EstimatedK,'NewK',r.EstimatedK,'ArchivedFallback',a.Fallback,'NewFallback',r.Fallback,...
    'ArchivedCorr',a.SourceCorrAll,'NewCorr',r.SourceCorrAll,'CorrAbsError',NaN,'BoundaryMaxErrorHz',Inf,'AnchorMaxErrorHz',Inf,'BaselineMatch',false);
if ~r.Success,return;end
if isnan(r.SourceCorrAll) && isnan(a.SourceCorrAll),b.CorrAbsError=0;
else,b.CorrAbsError=abs(r.SourceCorrAll-a.SourceCorrAll);end
b.BoundaryMaxErrorHz=vectorError(r.BoundariesHz,a.BoundariesHz);
b.AnchorMaxErrorHz=vectorError(r.AnchorHz,a.AnchorHz);
b.BaselineMatch=r.EstimatedK==a.EstimatedK && r.TrueK==a.TrueK && r.Fallback==a.Fallback && ...
    r.ExactK==a.ExactK && b.CorrAbsError<=1e-8 && b.BoundaryMaxErrorHz<=1e-6 && b.AnchorMaxErrorHz<=1e-6 && ...
    r.TrainN==a.TrainN && r.TestN==a.TestN && sameNumber(r.MatchedFraction,a.MatchedFraction,1e-8) && ...
    sameNumber(r.CrosstalkProxy,a.CrosstalkProxy,1e-8) && sameNumber(r.SourceEnergyRetention,a.SourceEnergyRetention,1e-8) && ...
    sameNumber(r.BoundaryErrorHz,a.BoundaryErrorHz,1e-8);
end
function y=sameNumber(a,b,tol)
y=(isnan(a)&&isnan(b))||(isfinite(a)&&isfinite(b)&&abs(a-b)<=tol);
end
function d=vectorError(a,b)
x=sscanf(char(a),'%f');y=sscanf(char(b),'%f');
if numel(x)~=numel(y),d=Inf;elseif isempty(x),d=0;else,d=max(abs(x-y));end
end
function T=joinRows(T,Q)
if isempty(T),T=Q;else,T=[T;Q];end
end
function persist(T,B,folder)
checkpoint(T,fullfile(folder,'WEIGHT_SENSITIVITY_RESULTS.csv'));
checkpoint(B,fullfile(folder,'BASELINE_REPRODUCTION.csv'));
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
        model=R01W_LEGACY_ENGINE('learn',Xtr,p);
        b=model.boundariesHz(:)';
        H=R01W_LEGACY_ENGINE('filters',b,p.fs,size(Xte,3));
        r.BoundarySource="Legacy CS-PMD/SVMB";
    else
        r.AlphaPower=cfg.alphaPower;r.BetaConcentration=cfg.betaCoherence;r.GammaStability=cfg.gammaStability;
        model=R01W_EEG_ENGINE('learn',Xtr,cfg.fs,cfg);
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
H=R01W_EEG_ENGINE('filters',f,b,fs,cfg.transitionHz);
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
% Exact assignment, padding with zero-score dummy columns for missed sources.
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
movefile(tmp,file,'f');
end
function t=vec(x)
t=string(sprintf('%.8g ',x));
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

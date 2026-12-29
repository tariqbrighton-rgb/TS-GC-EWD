function RUN_EXPERIMENT_D(cfg,out)
% NEW Experiment D1: independent train/test simulation, original C1 signal engine.
% Truth is NEVER passed to learnTSGCEWDModel or to nonoracle comparator construction.
% Each method uses identical generated datasets. Only two methods labelled
% DIAGNOSTIC deliberately use oracle true K or true centre midpoint.
scenarios=cfg.D.scenarios;
for ci=1:numel(scenarios)
    caseName=scenarios{ci};
    for seed=cfg.D.seedNumbers
        runFile=fullfile(out,sprintf('RUN_%s_seed%03d.csv',caseName,seed));
        if isfile(runFile)
            Old=readtable(runFile,'TextType','string');
            expectedCount=4+2*double(~contains(caseName,'Null'));
            if height(Old)==expectedCount && all(ismember(string(cfg.D.methods(1:expectedCount)),string(Old.Method)))
                fprintf('Already complete: %s seed %d (preserved)\n',caseName,seed);
                continue
            end
            error('Incomplete existing D output: %s. Preserve and investigate.',runFile);
        end
        dat=D_SYNTHETIC_GENERATOR(caseName,seed,cfg);
        trainX=dat.Xtrain;testX=dat.Xtest;fs=dat.fs;
        t=tic;
        auto=D_FROZEN_C1_ENGINE('learn',trainX,fs,cfg);
        autoLearn=toc(t);
        K=double(auto.Ksignal);
        assert(K>=2 && K<=10 && numel(auto.boundariesHz)==K+2);
        % Training-only same-K controls, identical to C1 where applicable.
        bUniform=D_FROZEN_C1_ENGINE('uniform',K,fs,cfg.residualCutoffHz);
        t=tic;
        [bPSD,psdFallback]=D_FROZEN_C1_ENGINE('psd',trainX,fs,K,cfg);
        tPSD=toc(t);
        t=tic;
        bPower=D_POWER_VALLEY_SAME_ANCHORS(auto,cfg);
        tPower=toc(t);
        assert(numel(bUniform)==numel(auto.boundariesHz) && ...
            numel(bPSD)==numel(auto.boundariesHz) && ...
            numel(bPower)==numel(auto.boundariesHz));
        % Diagnostic oracles are skipped for the null-control scenario (true K=0).
        rows=cell(0,20);
        methods=cfg.D.methods;
        for mid=1:numel(methods)
            name=methods{mid};
            truthUsed=double(mid>=5);
            if mid>=5 && dat.nTrueModes==0,continue;end
            bSelectTime=0;trainingSec=autoLearn;
            switch mid
                case 1
                    b=auto.boundariesHz;Kout=K;
                case 2
                    b=bUniform;Kout=K;
                case 3
                    b=bPSD;Kout=K;bSelectTime=tPSD;
                case 4
                    b=bPower;Kout=K;bSelectTime=tPower;
                case 5
                    oracleCfg=cfg;oracleCfg.K_signal_range=dat.nTrueModes;
                    t=tic;
                    oracleModel=D_FROZEN_C1_ENGINE('learn',trainX,fs,oracleCfg);
                    trainingSec=toc(t);
                    b=oracleModel.boundariesHz;Kout=oracleModel.Ksignal;
                    assert(Kout==dat.nTrueModes);
                case 6
                    Kout=dat.nTrueModes;
                    b=[0 dat.referenceMidpointsHz cfg.residualCutoffHz fs/2];
                otherwise
                    error('Unknown D comparator');
            end
            assert(all(diff(b)>0) && b(1)==0 && abs(b(end)-fs/2)<1e-9, ...
                   'Invalid D filter boundaries');
            t=tic;
            M=D_FROZEN_C1_ENGINE('filter',testX,fs,b);
            applySec=toc(t);
            assert(all(isfinite(M(:))));
            [score,crosstalk,matchCount]=D_SCORE_MODES(M,dat.StrueTest,Kout,dat.nTrueModes);
            % The published C1 analysis/synthesis windows obey sum H_k^2=1.
            % Simply summing the ANALYSIS modes is not the synthesis operation.
            % Include ALL bands, including high-frequency residual, in synthesis.
            frameErr=D_FRAME_RECONSTRUCTION_ERROR(testX,M,fs,b);
            if Kout==dat.nTrueModes && dat.nTrueModes>=2
                bErr=mean(abs(b(2:Kout)-dat.referenceMidpointsHz));
            else
                bErr=NaN;
            end
            if mid==3,psdFlag=double(psdFallback);else,psdFlag=0;end
            if mid==1,fallbackFlag=double(auto.fallbackUsed);else,fallbackFlag=NaN;end
            rows(end+1,:)={char(caseName),seed,char(name),cfg.D.numTrain,cfg.D.numTest,...
                dat.nTrueModes,Kout,abs(Kout-dat.nTrueModes),... 
                score,crosstalk,bErr,frameErr,matchCount,...
                fallbackFlag,psdFlag,trainingSec,applySec,bSelectTime,...
                truthUsed,char(D_FORMAT_BOUNDARIES(b))}; %#ok<AGROW>
        end
        vars={'Scenario','Seed','Method','NTrain','NTest','KTrue','KEstimated','KAbsoluteError',...
            'MeanTrueSourceRecoveryAbsCorr','SourceCrosstalkProxy','MidpointReferenceErrorHz',...
            'FrameSynthesisRelativeError','NMatchedTrueSources','AutoKFallback',...
            'PSDQuantileFallback','TrainingSeconds','ApplyOnlySeconds',...
            'BoundarySelectionSeconds','OracleTruthUsed','BoundariesHz'};
        T=cell2table(rows,'VariableNames',vars);
        assert(height(T)==4+2*double(dat.nTrueModes>0),'Unexpected methods per scenario');
        assert(all(T.KEstimated>=2) && all(T.KEstimated<=10));
        validRecovery=isfinite(T.MeanTrueSourceRecoveryAbsCorr);
        assert(all(T.MeanTrueSourceRecoveryAbsCorr(validRecovery)>=0 & ...
            T.MeanTrueSourceRecoveryAbsCorr(validRecovery)<=1));
        assert(all(isfinite(T.FrameSynthesisRelativeError)) && ...
               all(T.FrameSynthesisRelativeError<1e-8), ...
               'Analysis/synthesis frame closure failed; investigate frozen filters');
        if dat.nTrueModes==0
            assert(all(T.KTrue==0)&&all(T.KEstimated>=2),'Null case not behaving as specified');
            assert(all(isnan(T.MeanTrueSourceRecoveryAbsCorr)), ...
                'Null scenario must NOT be scored for source recovery');
        end
        D_ATOMIC_WRITETABLE(T,runFile);
        fprintf('D1 %-39s seed %2d | true K=%d | Auto K=%d | recovery=%s | fallback=%d\n',...
          caseName,seed,dat.nTrueModes,K,D_SCALAR_STRING(T.MeanTrueSourceRecoveryAbsCorr(1)),double(auto.fallbackUsed));
    end
end
% Consolidate all independently complete run files; leave per-case originals unchanged.
ff=dir(fullfile(out,'RUN_*.csv'));ALL=table();
for i=1:numel(ff)
    Q=readtable(fullfile(ff(i).folder,ff(i).name),'TextType','string');
    ALL=[ALL;Q]; %#ok<AGROW>
end
assert(height(ALL)>0);
D_ATOMIC_WRITETABLE(ALL,fullfile(out,'ALL_RUNS.csv'));
fprintf('Wrote %d total method-by-seed evaluations to %s\n',height(ALL),out);
end

function b=D_POWER_VALLEY_SAME_ANCHORS(model,cfg)
% NEW control, NOT included in original C1. Holds TS-selected peak anchors and
% mode count fixed. Selects boundaries using *power alone* between those peaks.
% No graph-coherence/stability contributions; the anchors remain TS-derived.
peaks=double(model.peakAnchorsHz(:).');
K=numel(peaks);
f=double(model.fEvidence(:).');p=double(model.Pn(:).');
b=zeros(1,K+2);b(1)=0;b(end-1)=cfg.residualCutoffHz;b(end)=cfg.fs/2;
for j=1:K-1
    a=peaks(j)+cfg.valleyGuardHz;
    z=peaks(j+1)-cfg.valleyGuardHz;
    if z<=a
        s=(peaks(j)+peaks(j+1))/2;
    else
        ok=find(f>=a & f<=z);
        if isempty(ok)
            s=(peaks(j)+peaks(j+1))/2;
        else
            % Deterministic tie break closest to the midpoint.
            pv=p(ok);lo=min(pv);ix=ok(abs(pv-lo)<1e-12);
            midpoint=(peaks(j)+peaks(j+1))/2;
            [~,ii]=min(abs(f(ix)-midpoint));s=f(ix(ii));
        end
    end
    b(j+1)=s;
end
% Do not silently apply ground truth to repair invalid boundaries.
if any(diff(b)<=.25)
    error('Power-valley control produced an invalid mode partition. Preserve and investigate.');
end
end

function [meanCorr,mix,matched]=D_SCORE_MODES(M,Strue,Kest,Ktrue)
% Truth used solely for post-hoc evaluation and one-to-one permutation matching.
% A missing true mode scores zero correlation / full crosstalk penalty.
% The same matching policy is applied to every method.
if Ktrue==0,meanCorr=NaN;mix=NaN;matched=0;return;end
assert(Ktrue<=3,'D1 scorer supports up to three simulated true sources.');
C=zeros(Ktrue,Kest);
for k=1:Ktrue
    gt=double(Strue(:,:,:,k));gt=gt(:);
    for j=1:Kest
        est=double(M(:,:,:,j));est=est(:);
        denom=sqrt(sum(gt.^2)*sum(est.^2));
        if denom>eps,C(k,j)=min(1,abs(sum(gt.*est)/denom));end
    end
end
n=max(Ktrue,Kest);
Cp=zeros(Ktrue,n);Cp(:,1:Kest)=C;
% Exhaustive one-to-one assignment. At most 10P3 = 720 combinations.
most=-Inf;assignment=zeros(1,Ktrue);
if Ktrue==2
    for i=1:n
        for j=1:n
            if j==i,continue;end
            score=Cp(1,i)+Cp(2,j);
            if score>most,most=score;assignment=[i j];end
        end
    end
elseif Ktrue==3
    for i=1:n
        for j=1:n
            if j==i,continue;end
            for k=1:n
                if k==i||k==j,continue;end
                score=Cp(1,i)+Cp(2,j)+Cp(3,k);
                if score>most,most=score;assignment=[i j k];end
            end
        end
    end
else
    error('Unsupported ground-truth K');
end
matchVals=zeros(1,Ktrue);cross=zeros(1,Ktrue);matched=0;
for k=1:Ktrue
    id=assignment(k);
    if id<=Kest
        matched=matched+1;
        matchVals(k)=C(k,id);
        wrong=1:Ktrue;wrong(wrong==k)=[];
        cross(k)=sum(C(wrong,id).^2)/(sum(C(:,id).^2)+eps);
    else
        cross(k)=1;
    end
end
meanCorr=mean(matchVals);
mix=mean(cross);
end

function err=D_FRAME_RECONSTRUCTION_ERROR(X,M,fs,b)
% Tight-frame ANALYSIS H_k X; SYNTHESIS applies H_k once more:
% FFT(X_recon) = sum_k H_k FFT(H_k X) = [sum_k H_k^2] FFT(X).
% The naive sum of analysis coefficients is NOT perfect reconstruction.
N=size(X,3);f=(0:N-1)*fs/N;freqFold=min(f,fs-f);
% Original C1 uses 1.50 Hz smooth transition, unmodified.
H=D_FROZEN_C1_ENGINE('filters',freqFold,b,fs,1.50);
assert(size(H,1)==size(M,4));
assert(max(abs(sum(H.^2,1)-1))<1e-10,'Frozen frame normalization failed');
Y=zeros(size(X));
for k=1:size(M,4)
    for r=1:size(X,1)
        A=reshape(M(r,:,:,k),[size(X,2),N]);
        B=real(ifft(fft(A,[],2).*H(k,:),[],2));
        Y(r,:,:)=Y(r,:,:)+reshape(B,[1 size(X,2) N]);
    end
end
d=X-Y;err=sqrt(sum(d(:).^2)/(sum(X(:).^2)+eps));
end

function text=D_FORMAT_BOUNDARIES(v)
text="["+strjoin(compose('%.3f',v),';')+"]";
end
function str=D_SCALAR_STRING(v)
if isnan(v),str='NA-null';else,str=sprintf('%.3f',v);end
end
function D_ATOMIC_WRITETABLE(T,file)
tmp=[file '.partial'];writetable(T,tmp,'FileType','text','Delimiter',',');movefile(tmp,file,'f');
end

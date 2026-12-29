function [foldT,predT,permT,summary]=H_evaluateSubject(X,y,cfg,ds,sid,assignment,baseline,negative)
% ALL THREE boundary conditions: same trial IDs, fold, preprocessing,
% 2 spatial modes + residual, 2 CSP pairs per mode, ridge logistic.
% Fixed 13 Hz and 18 Hz are design controls; they are NOT nested-tuned.
if nargin<8,negative=false;end
assert(size(X,2)==7 && size(X,3)==300);
conds={'Adaptive','Fixed13','Fixed18'};fixedHz=[nan,13,18];
rowF={};rowP={};rowM={};n=size(X,1);
for r=1:cfg.numRepeats
    v=assignment(assignment.Repeat==r,:);
    s=zeros(n,1);s(v.TrialIndex)=v.Fold;
    assert(all(s>0),'Missing held-out fold assignments.');
    for k=1:cfg.numFolds
        tr=find(s~=k);te=find(s==k);ytr=y(tr);yte=y(te);
        assert(isempty(intersect(tr,te)) && numel(unique(ytr))==2);
        if negative
            old=rng;co=onCleanup(@()rng(old));
            rng(cfg.rngSeed+80011+1000*r+31*k,'twister');
            trainY=ytr(randperm(numel(ytr)));clear co;
        else
            trainY=ytr;
        end
        fixedCfg=cfg;fixedCfg.K_signal_range=2;
        adaptive=learnTSGCEWDModel(X(tr,:,:),cfg.fs,fixedCfg);
        assert(adaptive.Ksignal==2 && numel(adaptive.boundariesHz)==4 && ...
            abs(adaptive.boundariesHz(3)-40)<1e-9,'Adaptive K2 structure changed');
        for j=1:numel(conds)
            cond=conds{j};
            if j==1
                b=adaptive.boundariesHz;fallback=double(adaptive.fallbackUsed);
            else
                b=[0 fixedHz(j) cfg.residualCutoffHz cfg.fs/2];
                fallback=nan;  % not applicable to fixed boundaries
            end
            assert(all(diff(b)>0) && b(2)>cfg.bandHz(1) && b(2)<cfg.bandHz(2));
            mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,b);
            mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,b);
            Ftr=zeros(numel(tr),8);Fte=zeros(numel(te),8);
            for mm=1:2
                cols=(mm-1)*4+(1:4);
                csp=trainCSP(squeeze(mtr(:,:,:,mm)),trainY,cfg.cspPairs,cfg.cspReg);
                Ftr(:,cols)=extractCSPFeatures(squeeze(mtr(:,:,:,mm)),csp.W);
                Fte(:,cols)=extractCSPFeatures(squeeze(mte(:,:,:,mm)),csp.W);
            end
            [yh,sc,att]=F_fitExplain(Ftr,trainY,Fte,cfg);
            [yh1,~,~]=F_fitExplain(Ftr(:,1:4),trainY,Fte(:,1:4),cfg);
            [yh2,~,~]=F_fitExplain(Ftr(:,5:8),trainY,Fte(:,5:8),cfg);
            replayDiff=nan;
            if j==1 && ~negative && ~isempty(baseline)
                p=baseline(baseline.Repeat==r & baseline.Fold==k,:);
                [ok,ix]=ismember(te,p.TrialIndex);
                assert(all(ok) && height(p)==numel(te),'Held-out E assignment inconsistent');
                assert(isequal(double(p.TrueLabel(ix)),yte) && ...
                    isequal(double(p.PredictedLabel(ix)),yh),...
                    'Adaptive H IS NOT an exact replay of frozen E; abort.');
                replayDiff=max(abs(double(p.Score(ix))-sc));
                assert(replayDiff<1e-5,'Original E score identity failed');
            end
            BA=100*balancedAccuracy(yte,yh);
            B1=100*balancedAccuracy(yte,yh1);
            B2=100*balancedAccuracy(yte,yh2);
            [permMean,permSD,permNum]=H_permuteBlocks(att,yte,cfg,ds,sid,r,k);
            rowF(end+1,:)={string(ds),string(sid),r,k,string(cond),numel(tr),numel(te), ...
                double(b(2)),fallback,BA,100*mean(yte==yh),B1,B2,...
                BA-B1,BA-B2,permMean(1),permMean(2),...
                mean(abs(att.mode1)),mean(abs(att.mode2)),...
                sum(att.selectedRaw<=4),sum(att.selectedRaw>=5),replayDiff}; %#ok<AGROW>
            for mode=1:2
                rowM(end+1,:)={string(ds),string(sid),r,k,string(cond),mode,...
                    BA,permMean(mode),permSD(mode),permNum}; %#ok<AGROW>
            end
            for ii=1:numel(te)
                rowP(end+1,:)={string(ds),string(sid),r,k,string(cond),te(ii),...
                    yte(ii),yh(ii),yh1(ii),yh2(ii),sc(ii),...
                    att.logit(ii),att.bias,att.mode1(ii),att.mode2(ii),...
                    double(yh(ii)==yte(ii))}; %#ok<AGROW>
            end
            fprintf('%s %s r%02d f%d %-8s BA %.2f%% M1 %.2f M2 %.2f b=%.2f Hz\n',...
                ds,sid,r,k,cond,BA,permMean(1),permMean(2),b(2));
        end
    end
end
foldT=cell2table(rowF,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','NTrain','NTest','BoundaryHz','Fallback','BalancedAccuracy',...
    'Accuracy','Mode1OnlyBA','Mode2OnlyBA','DeltaFullMinusMode1Only',...
    'DeltaFullMinusMode2Only','DropPermuteMode1BA','DropPermuteMode2BA',...
    'MeanAbsMode1Logit','MeanAbsMode2Logit','SelectedMode1Features',...
    'SelectedMode2Features','EReplayMaxScoreDifference'});
predT=cell2table(rowP,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','TrialIndex','TrueLabel','PredictedLabel','Mode1OnlyPredicted',...
    'Mode2OnlyPredicted','Score','TotalLogit','Intercept','Mode1Logit',...
    'Mode2Logit','Correct'});
permT=cell2table(rowM,'VariableNames',{'Dataset','Subject','Repeat','Fold',...
    'Condition','Mode','OriginalBA','MeanPermutedBA','SDPermutedBA','NPermutations'});
rows=cell(numel(conds),13);
for i=1:numel(conds)
    idx=strcmp(string(foldT.Condition),conds{i}); T=foldT(idx,:);
    rows(i,:)={string(ds),string(sid),string(conds{i}),numel(y),height(T),...
        mean(T.BalancedAccuracy),mean(T.Mode1OnlyBA),mean(T.Mode2OnlyBA),...
        mean(T.DropPermuteMode1BA),mean(T.DropPermuteMode2BA),...
        median(T.BoundaryHz),mean(T.Fallback,'omitnan'),...
        mean(T.MeanAbsMode1Logit-T.MeanAbsMode2Logit)};
end
summary=cell2table(rows,'VariableNames',{'Dataset','Subject','Condition','NTrials',...
    'NFolds','MeanBA','MeanMode1OnlyBA','MeanMode2OnlyBA',...
    'MeanDropPermuteMode1BA','MeanDropPermuteMode2BA','MedianBoundaryHz',...
    'FallbackFraction','MeanAbsLogitDifference'});
end

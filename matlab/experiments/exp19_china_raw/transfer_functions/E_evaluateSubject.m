function [F,P,D,A]=E_evaluateSubject(X,y,cfg,ds,subj)
% PRIMARY question: equal-mode, equal-CSP-feature EEG comparison.
% FOUR methods; all fixed at TWO signal modes; all use 4 CSP log-variance
% features per mode, fixed ridge logistic, identical 5-fold 10-repeat splits.
% MEMD/MVMD are run independently on ONE trial at a time: neither a train
% trial nor another held-out trial can influence a target trial's modes.
% MEWT learns mean-spectrum boundaries ONLY on this fold's training data.
% TS learns its complete frozen model ONLY from fold training data.
methods={'TSGCEWD_FixedK2','MEMD_FixedK2','MVMD_FixedK2', ...
    'MEWT_MeanSpectrum_AdaptedK2'};
n=size(X,1); Frows={}; Prows={}; Drows={}; Arows={};
% Label-free, trial-isolated transforms are cacheable across CV folds.
[mm, tMemd, rawMemd]=E_precompute(X,cfg,ds,subj,'MEMD');
[vm, tMvmd, rawMvmd]=E_precompute(X,cfg,ds,subj,'MVMD');
for r=1:cfg.numRepeats
    splits=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    Arows=[Arows;num2cell([repmat(r,n,1),(1:n)',splits,y])]; %#ok<AGROW>
    for k=1:cfg.numFolds
        tr=find(splits~=k);te=find(splits==k);
        assert(isempty(intersect(tr,te)) && numel(tr)+numel(te)==n,'TRAIN/TEST leakage');
        yt=y(tr); yy=y(te);
        % Per-fold fit: no information from te is passed to either learner.
        fixedCfg=cfg; fixedCfg.K_signal_range=2;
        tsT=tic; model=learnTSGCEWDModel(X(tr,:,:),cfg.fs,fixedCfg);
        tsLearnSec=toc(tsT);
        assert(model.Ksignal==2,'Frozen TS fixed K2 failed');
        mewtT=tic; [boundMewt,mewtFallback,mewtPeaks]=E_mewtMeanSpectrumBoundaries(X(tr,:,:),cfg);
        mewtLearnSec=toc(mewtT);
        for j=1:numel(methods)
            method=methods{j}; t=tic;
            switch j
                case 1
                    Mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,model.boundariesHz);
                    Mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,model.boundariesHz);
                    bounds=string(vectorToString(model.boundariesHz));
                    extraModelTime=tsLearnSec; fallback=double(model.fallbackUsed);
                    rawCounts=nan; meanTrialTime=nan;
                case 2
                    Mtr=double(mm(tr,:,:,:));Mte=double(mm(te,:,:,:));
                    bounds="PER-TRIAL MEMD IMFS (frequency-sorted)";
                    extraModelTime=0; fallback=0;
                    rawCounts=mean(rawMemd);meanTrialTime=mean(tMemd);
                case 3
                    Mtr=double(vm(tr,:,:,:));Mte=double(vm(te,:,:,:));
                    bounds="PER-TRIAL MVMD (frequency-sorted)";
                    extraModelTime=0;fallback=0;
                    rawCounts=mean(rawMvmd);meanTrialTime=mean(tMvmd);
                case 4
                    Mtr=applyTSGCEWDFilterBank(X(tr,:,:),cfg.fs,boundMewt);
                    Mte=applyTSGCEWDFilterBank(X(te,:,:),cfg.fs,boundMewt);
                    bounds=string(vectorToString(boundMewt));
                    extraModelTime=mewtLearnSec;fallback=double(mewtFallback);
                    rawCounts=nan;meanTrialTime=nan;
            end
            mdlK=struct('Ksignal',2);
            [Ftr,Fte,~]=trainExtractModeCSP(Mtr,yt,Mte,mdlK,cfg);
            assert(size(Ftr,2)==8 && size(Fte,2)==8, ...
                'Each method must extract exactly 8 raw features (2 modes x 4 CSP)');
            [yh,sc,nRaw,nSelected,note]=trainPredictLogisticTrainOnly(Ftr,yt,Fte,cfg);
            assert(nRaw==8 && numel(yh)==numel(te),'Feature/held-out counts differ');
            acc=100*mean(yh==yy);ba=100*balancedAccuracy(yy,yh);
            mf=100*B_macroF1(yy,yh); kap=cohenKappa(yy,yh);
            foldDownstreamSec=toc(t);
            Frows(end+1,:)={ds,subj,method,r,k,numel(tr),numel(te), ...
                acc,ba,mf,kap,2,nRaw,nSelected,foldDownstreamSec,extraModelTime, ...
                meanTrialTime,rawCounts,fallback}; %#ok<AGROW>
            Drows(end+1,:)={ds,subj,method,r,k,bounds,string(note), ...
                tsLearnSec,mewtLearnSec,string(vectorToString(mewtPeaks)), ...
                meanTrialTime,rawCounts,fallback}; %#ok<AGROW>
            for v=1:numel(te)
                Prows(end+1,:)={ds,subj,method,r,k,te(v),yy(v),yh(v),double(sc(v))}; %#ok<AGROW>
            end
        end
        fprintf('E %s %s: repeat %d/%d fold %d/%d (4/4 methods)\n', ...
            ds,subj,r,cfg.numRepeats,k,cfg.numFolds);
    end
end
F=cell2table(Frows,'VariableNames',{'Dataset','Subject','Method','Repeat','Fold', ...
    'NTrain','NTest','AccuracyPercent','BalancedAccuracyPercent', ...
    'MacroF1Percent','Kappa','Ksignal','NfeaturesRaw','NfeaturesSelected', ...
    'DownstreamSeconds','FoldModeLearnSeconds','MeanTrialDecompositionSeconds', ...
    'MeanRawIMFCount','Fallback'});
P=cell2table(Prows,'VariableNames',{'Dataset','Subject','Method','Repeat', ...
    'Fold','TrialIndex','TrueLabel','PredictedLabel','Score'});
D=cell2table(Drows,'VariableNames',{'Dataset','Subject','Method','Repeat', ...
    'Fold','BoundariesOrModeAlignment','Note','TSLearnSeconds','MEWTLearnSeconds', ...
    'MEWTPeakAnchors','MeanTrialDecompositionSeconds','MeanRawIMFCount','Fallback'});
A=cell2table(Arows,'VariableNames',{'Repeat','TrialIndex','Fold','Label'});
end

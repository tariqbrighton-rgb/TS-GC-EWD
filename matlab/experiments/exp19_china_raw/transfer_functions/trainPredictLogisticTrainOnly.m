function [yhat,score,nRaw,nSel,note] = trainPredictLogisticTrainOnly(FtrRaw,ytr,FteRaw,cfg)
    nRaw=size(FtrRaw,2); note='';
    % Strict TRAIN-ONLY determination; do not examine held-out data to retain columns.
    good=all(isfinite(FtrRaw),1) & std(FtrRaw,0,1)>1e-10;
    Ftr=FtrRaw(:,good); Fte=FteRaw(:,good);
    if isempty(Ftr), error('No finite, variable training features.'); end
    [Ftr,mu,sigma]=zscoreTrain(Ftr);
    % Test-set missing values receive the TRAINING mean (z-score zero).
    badTest=~isfinite(Fte);
    if any(badTest(:))
        trainMeans=repmat(mu,size(Fte,1),1);
        Fte(badTest)=trainMeans(badTest);
        note='Nonfinite test values imputed with training means';
    end
    Fte=zscoreApply(Fte,mu,sigma);
    if cfg.useFeatureSelection
        idx=rankFeaturesTstat(Ftr,ytr,cfg.maxSelectedFeatures);
        Ftr=Ftr(:,idx); Fte=Fte(:,idx);
    end
    nSel=size(Ftr,2);
    M=fitclinear(Ftr,ytr(:),'Learner','logistic','Regularization','ridge', ...
        'ClassNames',[1;2], 'Lambda',cfg.ridgeLambda);
    [yhat,rawScore]=predict(M,Fte);
    yhat=double(yhat(:));
    score=extractPositiveClassScore(rawScore,yhat);
end

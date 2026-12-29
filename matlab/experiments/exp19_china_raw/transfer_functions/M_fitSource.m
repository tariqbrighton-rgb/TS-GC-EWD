function model=M_fitSource(X,y,cfg,name)
assert(size(X,2)==7 && size(X,3)==300 && numel(unique(y))==2);
if strcmp(name,'CSP_8_30')
    boundary=nan;fallback=nan;
    Xf=bandpassEpochs(X,cfg.fs,[8 30]);
    c=trainCSP(Xf,y,cfg.cspPairs,cfg.cspReg);
    F=extractCSPFeatures(Xf,c.W);
    filters={c.W};
else
    if strcmp(name,'Adaptive')
        adapCfg=cfg;adapCfg.K_signal_range=2;
        derived=learnTSGCEWDModel(X,cfg.fs,adapCfg);
        assert(derived.Ksignal==2 && numel(derived.boundariesHz)==4, ...
            'Adaptive model returned unexpected K/boundary count');
        b=derived.boundariesHz;fallback=double(derived.fallbackUsed);
    elseif strcmp(name,'Fixed13')
        b=[0 13 40 cfg.fs/2];fallback=nan;
    elseif strcmp(name,'Fixed18')
        b=[0 18 40 cfg.fs/2];fallback=nan;
    else
        error('Unrecognised frozen condition %s',name);
    end
    boundary=double(b(2));
    assert(all(diff(b)>0) && b(end)==cfg.fs/2);
    modes=applyTSGCEWDFilterBank(X,cfg.fs,b);
    F=zeros(numel(y),8);filters=cell(1,2);
    for m=1:2
        col=(m-1)*4+(1:4);
        ci=trainCSP(squeeze(modes(:,:,:,m)),y,cfg.cspPairs,cfg.cspReg);
        filters{m}=ci.W;
        F(:,col)=extractCSPFeatures(squeeze(modes(:,:,:,m)),ci.W);
    end
end
keep=all(isfinite(F),1) & std(F,0,1)>1e-10;
assert(any(keep),'No valid source features');
Fgood=F(:,keep);
[Z,mu,sigma]=zscoreTrain(Fgood);
indices=1:size(Z,2);
if cfg.useFeatureSelection
    indices=rankFeaturesTstat(Z,y,cfg.maxSelectedFeatures);
end
classifier=fitclinear(Z(:,indices),y(:),'Learner','logistic', ...
    'Regularization','ridge','ClassNames',[1;2],'Lambda',cfg.ridgeLambda);
model=struct('Name',name,'BoundaryHz',boundary, ...
    'Fallback',fallback,'FilterBoundaries',[], ...
    'SpatialFilters',{filters},'FeatureKeep',keep, ...
    'Mu',mu,'Sigma',sigma,'SelectedColumns',indices, ...
    'Classifier',classifier,'NFeaturesSelected',numel(indices), ...
    'NSourceTrials',numel(y),'NSourceClass1',nnz(y==1), ...
    'NSourceClass2',nnz(y==2));
if ~strcmp(name,'CSP_8_30'),model.FilterBoundaries=b;end
end

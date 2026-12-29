function [pred,score]=M_predict(model,X,cfg)
assert(size(X,2)==7 && size(X,3)==300);
if strcmp(model.Name,'CSP_8_30')
    Xf=bandpassEpochs(X,cfg.fs,[8 30]);
    F=extractCSPFeatures(Xf,model.SpatialFilters{1});
else
    modes=applyTSGCEWDFilterBank(X,cfg.fs,model.FilterBoundaries);
    F=zeros(size(X,1),8);
    for m=1:2
        col=(m-1)*4+(1:4);
        F(:,col)=extractCSPFeatures(squeeze(modes(:,:,:,m)), ...
            model.SpatialFilters{m});
    end
end
F=F(:,model.FeatureKeep);
bad=~isfinite(F);
if any(bad(:))
    mu=repmat(model.Mu,size(F,1),1);
    F(bad)=mu(bad);
end
Z=zscoreApply(F,model.Mu,model.Sigma);
Z=Z(:,model.SelectedColumns);
assert(all(isfinite(Z(:))),'Target features nonfinite after SOURCE-only transform');
[pred,scores]=predict(model.Classifier,Z);
pred=double(pred(:));
score=extractPositiveClassScore(scores,pred);
assert(all(isfinite(score)),'Nonfinite classifier score');
end

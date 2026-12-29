function [yhat,sc,att]=F_fitExplain(FtrRaw,ytr,FteRaw,cfg)
% EXACT same preprocessing/selection/fit order as E's trainPredictLogisticTrainOnly.
assert(size(FtrRaw,2)==size(FteRaw,2));nRaw=size(FtrRaw,2);
good=all(isfinite(FtrRaw),1) & std(FtrRaw,0,1)>1e-10;
assert(any(good),'F: no variable finite features');
tr=FtrRaw(:,good);te=FteRaw(:,good);
[tr,mu,sigma]=zscoreTrain(tr);
bad=~isfinite(te);
if any(bad(:)),m=repmat(mu,size(te,1),1);te(bad)=m(bad);end
te=zscoreApply(te,mu,sigma);
select=(1:size(tr,2));
if cfg.useFeatureSelection
    select=rankFeaturesTstat(tr,ytr,cfg.maxSelectedFeatures);
    tr=tr(:,select);te=te(:,select);
end
M=fitclinear(tr,ytr(:),'Learner','logistic','Regularization','ridge',...
    'ClassNames',[1;2],'Lambda',cfg.ridgeLambda);
[yhat,rawScore]=predict(M,te);yhat=double(yhat(:));
sc=extractPositiveClassScore(rawScore,yhat);
beta=double(M.Beta(:)); bias=double(M.Bias);
logits=double(te*beta+bias);
assert(all(isfinite(logits)) && numel(beta)==size(te,2),'F: invalid logits');
% Ridge-logistic signed decision value must predict class 2 at positive sign.
phat=ones(numel(logits),1);phat(logits>=0)=2;
assert(isequal(phat,yhat),'F: logistic orientation or score transform differs');
z=zeros(size(te,1),nRaw); kept=find(good); selectedRaw=kept(select);
z(:,selectedRaw)=te.*reshape(beta,1,[]);
att=struct();att.bias=bias;att.beta=beta;att.selectedRaw=selectedRaw;
att.Ztrain=tr;att.Ztest=te;att.logit=logits;att.probability=1./(1+exp(-max(min(logits,700),-700)));
assert(max(abs(sum(z,2)+bias-logits))<1e-8,'F: attribution additivity failed');
if nRaw==8
    att.mode1=sum(z(:,1:4),2);att.mode2=sum(z(:,5:8),2);
else
    att.mode1=nan(numel(logits),1);att.mode2=nan(numel(logits),1);
end
end

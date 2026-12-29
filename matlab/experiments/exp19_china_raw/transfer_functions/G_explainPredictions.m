function [permRows,limeRows]=G_explainPredictions(att, yTest, yhat, ds, sid, rep, fold, cfg)
% Grouped held-out permutation in STANDARDISED CSP-feature space; selected
% coordinates within each mode are permuted as one block to preserve their
% within-mode correlation. Exact unchanged F/E fitted model is used.
zt=att.Ztest; ztr=att.Ztrain; beta=att.beta(:); b=att.bias;
assert(size(zt,2)==numel(beta));
original=zt*beta+b;
assert(max(abs(original-att.logit))<1e-9,'G original logit changed');
baseBA=100*balancedAccuracy(yTest,yhat);
seed=mod(double(cfg.rngSeed)+10000*rep+173*fold+31*sum(double(sid))+7*sum(double(ds)),2^31-1);
state=rng; c=onCleanup(@()rng(state));rng(seed,'twister');
nPerm=32; permRows=cell(2,11);
for mode=1:2
    if mode==1,sel=att.selectedRaw<=4; else,sel=att.selectedRaw>=5;end
    permBA=zeros(nPerm,1);
    for it=1:nPerm
        z=zt;
        if any(sel)
            % Permute whole feature block; leave other mode unchanged.
            perm=randperm(size(zt,1));
            z(:,sel)=zt(perm,sel);
        end
        yy=ones(size(yTest));yy(z*beta+b>=0)=2;
        permBA(it)=100*balancedAccuracy(yTest,yy);
    end
    permRows(mode,:)={ds,sid,rep,fold,mode,baseBA,mean(permBA), ...
        baseBA-mean(permBA),std(permBA),nPerm,numel(yTest)};
end
% LIME probability surrogate is explanatory DIAGNOSTIC, not a new classifier.
% The exact SHAP logit terms use training-standardisation mean reference;
% zero-centred training variables make this the standard interventional
% independent-feature linear SHAP baseline (correlations not modelled).
idx=[find(yTest==1,1,'first'),find(yTest==2,1,'first')];
idx=unique(idx(idx>0),'stable');
limeRows=cell(numel(idx),17);ref=mean(ztr,1);
base=b+ref*beta;
for h=1:numel(idx)
    t=idx(h);p=zt(t,:);
    shap=(p-ref).*beta';
    shap1=sum(shap(att.selectedRaw<=4));
    shap2=sum(shap(att.selectedRaw>=5));
    assert(abs(base+shap1+shap2-att.logit(t))<1e-8, 'SHAP additivity failed');
    [r2,loc1,loc2,plocal]=G_LIME(ztr,p,beta,b,att.selectedRaw);
    limeRows(h,:)={ds,sid,rep,fold,t,yTest(t),yhat(t),att.logit(t), ...
        att.probability(t),base,shap1,shap2, ...
        abs(base+shap1+shap2-att.logit(t)),plocal,r2,loc1,loc2};
end
clear c;
end

function [r2,contrib1,contrib2,p0]=G_LIME(trainZ,target,beta,b,rawFeatureIDs)
% LIME-style local weighted ridge model of the original model PROBABILITY.
% Perturbations use training-derived, correlated Gaussian variations in the
% 8-D (or selected) CSP space. They do not represent raw EEG trials.
p=size(trainZ,2); n=360;
S=cov(trainZ,0);if ~isequal(size(S),[p p]), S=eye(p);end
S=(S+S')/2+1e-4*eye(p);
[R,ok]=chol(S,'lower');
if ok~=0
    [V,D]=eig(S);R=V*diag(sqrt(max(real(diag(D)),1e-4)));
end
q=repmat(target,n,1)+0.45*randn(n,p)*R';
X=[ones(n,1),q-target];
logit=q*beta+b;
yprob=1./(1+exp(-max(min(logit,40),-40)));
d2=sum(((q-target).^2),2);
h=max(1,0.75*p);w=exp(-d2/h);
A=X'*(X.*w)+diag([1e-8;repmat(1e-4,p,1)]);
gamma=A\(X'*(w.*yprob));
fitted=X*gamma;
ymean=sum(w.*yprob)/sum(w);
r2=1-sum(w.*(yprob-fitted).^2)/max(eps,sum(w.*(yprob-ymean).^2));
ref=mean(trainZ,1);
effects=(target-ref).*gamma(2:end)';
contrib1=sum(effects(rawFeatureIDs<=4));
contrib2=sum(effects(rawFeatureIDs>=5));
p0=1./(1+exp(-max(min(target*beta+b,40),-40)));
end

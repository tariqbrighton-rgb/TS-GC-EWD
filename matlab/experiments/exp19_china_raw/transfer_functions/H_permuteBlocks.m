function [drop,stdev,nPerm]=H_permuteBlocks(att,yte,cfg,ds,sid,r,k)
% Frozen-model grouped permutation of held-out CSP features; 64 draws.
% Joint within-mode shuffle; NOT a conditional importance estimator.
nPerm=64;drop=zeros(1,2);stdev=zeros(1,2);
zt=att.Ztest;beta=att.beta(:);bias=att.bias;
orig=ones(numel(yte),1);orig(zt*beta+bias>=0)=2;
base=100*balancedAccuracy(yte,orig);
state=rng;cleanup=onCleanup(@()rng(state));
seed=mod(double(cfg.rngSeed)+1117*r+203*k+31*sum(double(sid))+7*sum(double(ds)),2^31-1);
rng(seed,'twister');
% Same pseudo-random permutation sequence across boundary conditions.
perms=zeros(nPerm,numel(yte));
for j=1:nPerm,perms(j,:)=randperm(numel(yte));end
for mode=1:2
    if mode==1,idx=att.selectedRaw<=4;else,idx=att.selectedRaw>=5;end
    bs=zeros(nPerm,1);
    for j=1:nPerm
        tmp=zt;
        if any(idx),tmp(:,idx)=zt(perms(j,:),idx);end
        yhat=ones(numel(yte),1);yhat(tmp*beta+bias>=0)=2;
        bs(j)=100*balancedAccuracy(yte,yhat);
    end
    drop(mode)=base-mean(bs);stdev(mode)=std(bs);
end
end

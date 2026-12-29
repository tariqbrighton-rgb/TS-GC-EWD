function [q,nAll]=E_mvmdTrial(x,cfg)
% Original MVMD file was MVMD_ver1.m but declared MVMD_new internally.
% In this package it is renamed MVMD_new.m, with identical bytes.
[u,~,~]=MVMD_new(double(x),cfg.EmvmdAlpha,cfg.EmvmdTau, ...
    cfg.EfixedK,cfg.EmvmdDC,cfg.EmvmdInit,cfg.EmvmdTol);
assert(ndims(u)==3 && size(u,1)==cfg.EfixedK && ...
    size(u,2)==size(x,2) && size(u,3)==size(x,1), ...
    'Authentic MVMD return shape unexpectedly changed');
cent=zeros(1,cfg.EfixedK);
for t=1:cfg.EfixedK
    s=squeeze(u(t,:,:)).'; [~,cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,a]=sort(cent,'ascend');
q=permute(u(a,:,:),[3 2 1]);nAll=cfg.EfixedK;
end

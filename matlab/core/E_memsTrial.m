function [q,nAll]=E_memsTrial(x,cfg)
% Original Mandic/Rehman MEMD: channel count x #IMFs x #samples.
% x is ONLY one (channels x samples) trial, avoiding transductive pooling.
raw=memd(double(x.'),cfg.EmemdDirections,'stop');
assert(ndims(raw)==3 && size(raw,1)==size(x,1) && size(raw,3)==size(x,2), ...
    'Authentic MEMD return shape unexpectedly changed');
nAll=size(raw,2);assert(nAll-1>=cfg.EfixedK,'MEMD returned fewer than K non-residual IMFs');
% Select the K IMFs with greatest IN-BAND energy, independently per trial.
% Such selection can favor noise; this limitation is prespecified.
vals=zeros(1,nAll-1);cent=zeros(1,nAll-1);
for t=1:nAll-1
    s=squeeze(raw(:,t,:));[vals(t),cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,ord]=sortrows([-vals(:),cent(:)],[1 2]);
keep=ord(1:cfg.EfixedK);[~,a]=sort(cent(keep),'ascend');keep=keep(a);
q=permute(raw(:,keep,:),[1 3 2]);
end

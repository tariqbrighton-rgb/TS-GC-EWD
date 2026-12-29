function [X,y,T]=B_commonPreprocess(X,y,fs,T,cfg)
% Fixed resampling of EACH EPOCH (not the continuous EEG); anti-alias FIR in resample.
assert(fs>=cfg.fs,'No upsampling required/expected.');
[p,q]=rat(cfg.fs/fs,1e-10);
n=size(X,1);ch=size(X,2);tgt=round(diff(cfg.epochSec)*cfg.fs);
Xnew=zeros(n,ch,tgt);
for i=1:n
    Xi=squeeze(X(i,:,:))';
    if p~=q,Yi=resample(Xi,p,q);else,Yi=Xi;end
    assert(size(Yi,1)==tgt,'Resample length mismatch: expected %d got %d',tgt,size(Yi,1));
    assert(all(isfinite(Yi(:))),'Nonfinite EEG after resampling');
    Xnew(i,:,:)=Yi';
end
X=bandpassEpochs(Xnew,cfg.fs,cfg.bandHz);
X=X-mean(X,3);
assert(all(isfinite(X(:))),'Bad preprocessing data');
y=double(y(:));assert(height(T)==numel(y),'Trial metadata mismatch');
end

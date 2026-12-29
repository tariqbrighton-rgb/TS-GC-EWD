function [f,P,FRA]=R04_irasa(X,fs)
% IRASA implementation: paired h and 1/h resampling; fixed numerical sample
% rate and sample window, reciprocal frequency warping; geometric mean then
% median over pairs. This is not specparam or a source-separation method.
[n,nc,N]=size(X);assert(N==round(3*fs)&&fs>=100&&all(isfinite(X(:))),'Unexpected native spectral data');
Z=reshape(permute(double(X),[3 2 1]),N,[]);Z=Z-mean(Z,1);
w=hann(round(1.5*fs),'periodic');ov=floor(numel(w)/2);nfft=round(4*fs);
[raw,ff]=pwelch(Z,w,ov,nfft,fs,'onesided');keep=ff>=5-1e-9&ff<=31+1e-9;f=ff(keep)';raw=raw(keep,:);
assert(numel(f)==105&&all(abs(diff(f)-0.25)<1e-8),'IRASA frequency-grid mismatch.');
h=1.10:0.05:1.50;assert(max(f)*max(h)<fs/2,'IRASA evaluated upper frequency exceeds Nyquist');
g=zeros(numel(f),size(Z,2),numel(h));
for j=1:numel(h)
    [p,q]=rat(h(j),1e-10);up=resample(Z,p,q);dn=resample(Z,q,p);
    assert(size(up,1)>=numel(w)&&size(dn,1)>=numel(w),'Insufficient IRASA window');
    U=pwelch(up,w,ov,nfft,fs,'onesided');L=pwelch(dn,w,ov,nfft,fs,'onesided');
    g(:,:,j)=sqrt(max(U(keep,:),0)).*sqrt(max(L(keep,:),0));
    clear up dn U L;
end
fr=median(g,3);assert(all(isfinite(raw(:)))&&all(isfinite(fr(:)))&&all(raw(:)>=0)&&all(fr(:)>=0),'Invalid IRASA PSD');
P=permute(reshape(raw,numel(f),nc,n),[3 2 1]);FRA=permute(reshape(fr,numel(f),nc,n),[3 2 1]);
end

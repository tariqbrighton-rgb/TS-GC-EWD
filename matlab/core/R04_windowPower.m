function [bp,pp]=R04_windowPower(X,fs,band,mb,mt)
[n,nc,nt]=size(X);assert(numel(mb)==nt&&numel(mt)==nt&&any(mb)&&any(mt),'Physiology masks mismatch');
[b,a]=butter(4,band/(fs/2),'bandpass');Z=reshape(permute(X,[3 2 1]),nt,[]);Z=filtfilt(b,a,double(Z));Z=permute(reshape(Z,nt,nc,n),[3 2 1]);
bp=mean(Z(:,:,mb).^2,3);pp=mean(Z(:,:,mt).^2,3);
assert(all(isfinite(bp(:)))&&all(isfinite(pp(:)))&&all(bp(:)>=0)&&all(pp(:)>=0),'Invalid physiological band powers');
end
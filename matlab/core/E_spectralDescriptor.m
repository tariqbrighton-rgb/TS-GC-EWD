function [mass,cent]=E_spectralDescriptor(s,fs,band)
% s: channels x time, original multivariate IMF with no other-trial data
N=size(s,2);sp=abs(fft(s,[],2)).^2;freq=(0:floor(N/2))*fs/N;
sp=sp(:,1:numel(freq));ok=freq>=band(1) & freq<=band(2);
p=sum(sp(:,ok),1);f=freq(ok);mass=sum(p);
if mass<1e-15,cent=mean(band);else,cent=sum(f.*p)/mass;end
end

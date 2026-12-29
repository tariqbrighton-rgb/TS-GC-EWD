function [b,fellBack]=C_psdQuantileBoundaries(Xtrain,fs,K,cfg)
% Only TRAINING EEG is used; boundaries depend on spectral POWER but not
% coherence, trial-stability evidence, or class labels.
fellBack=false;
N=size(Xtrain,3);nfft=max(512,2^nextpow2(N));
f=(0:nfft/2)*fs/nfft;
mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
fb=f(mask);mass=zeros(1,numel(fb));
for i=1:size(Xtrain,1)
    F=fft(squeeze(Xtrain(i,:,:)),nfft,2);
    v=abs(F(:,1:nfft/2+1)).^2;
    mass=mass+sum(v(:,mask),1);
end
mass=max(mass,0)+eps;
cumulative=cumsum(mass)./sum(mass);
edges=zeros(1,K-1);
for ii=1:K-1
    [~,idx]=min(abs(cumulative-ii/K));
    edges(ii)=fb(idx);
end
% Strictly increasing, and no boundary placed at/beyond 40 Hz.
% If quantiles collide due to concentrated peaks, use a documented
% equal-width fall-back for the PSD-only control (no test-set access).
if any(diff([0 edges cfg.residualCutoffHz])<0.5)
    eq=C_equalWidthBoundaries(K,fs,cfg.residualCutoffHz);
    b=eq;fellBack=true;return
end
b=[0 edges cfg.residualCutoffHz fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

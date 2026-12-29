function [X,y]=H_syntheticEEG(cfg,seed)
% Known planted spectral components, SENSOR-level only, NOT source ground truth.
s=rng; clean=onCleanup(@()rng(s));rng(seed,'twister');
fs=cfg.fs;ns=round(diff(cfg.epochSec)*fs);t=(0:ns-1)/fs;
n=120;c=7;X=zeros(n,c,ns);y=[ones(n/2,1);2*ones(n/2,1)];
y=y(randperm(n));
for i=1:n
    eeg=0.65*randn(c,ns);
    a=2.0; b=2.0;
    % C3 channel 3 / C4 channel 5: deliberately reversed class modulation.
    ampL=a*(1.75*(y(i)==1)+0.65*(y(i)==2));
    ampR=a*(0.65*(y(i)==1)+1.75*(y(i)==2));
    eeg(3,:)=eeg(3,:)+ampL*sin(2*pi*10*t+2*pi*rand);
    eeg(5,:)=eeg(5,:)+ampR*sin(2*pi*10*t+2*pi*rand);
    eeg(4,:)=eeg(4,:)+b*sin(2*pi*21*t+2*pi*rand);
    % A local, jittering interference component at FC1: label independent.
    eeg(1,:)=eeg(1,:)+3.0*sin(2*pi*(27+5*rand)*t+2*pi*rand);
    X(i,:,:)=eeg;
end
X=bandpassEpochs(X,fs,cfg.bandHz);X=X-mean(X,3);
end

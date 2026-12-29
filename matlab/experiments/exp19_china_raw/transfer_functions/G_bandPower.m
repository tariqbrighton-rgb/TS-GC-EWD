function p=G_bandPower(X,fs,bands)
nTrial=size(X,1);nChan=size(X,2);nT=size(X,3);
p=zeros(nTrial,nChan,size(bands,1));
w=0.5-0.5*cos(2*pi*(0:nT-1)/(nT-1));
ff=(0:floor(nT/2))*fs/nT;
for i=1:nTrial
    xx=squeeze(X(i,:,:)).*repmat(w,nChan,1);
    fftx=fft(xx,[],2);power=abs(fftx(:,1:numel(ff))).^2;
    for b=1:size(bands,1)
        keep=ff>=bands(b,1)&ff<bands(b,2);
        p(i,:,b)=mean(power(:,keep),2)';
    end
end
end

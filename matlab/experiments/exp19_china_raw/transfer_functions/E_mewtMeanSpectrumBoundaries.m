function [b,fallBack,anchors]=E_mewtMeanSpectrumBoundaries(Xtrain,cfg)
% Harmonised MEWT adaptation of Sadiq et al. (IEEE Access, 2019):
% shared MEAN CHANNEL MAGNITUDE SPECTRUM + multi-scale spectral peaks.
% No graph, no covariance, no trial stability, no TS-selected anchors.
% Independent training-only discovery; K = 2 fixed a priori for all four.
assert(cfg.EfixedK==2,'This frozen version supports K=2 only');
T=size(Xtrain,3);nfft=max(1024,2^nextpow2(T));
f=(0:nfft/2)*cfg.fs/nfft;mag=zeros(1,numel(f));
for i=1:size(Xtrain,1)
    z=abs(fft(squeeze(Xtrain(i,:,:)),nfft,2));
    mag=mag+mean(z(:,1:numel(f)),1);
end
mag=mag/(size(Xtrain,1)+eps);mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
freq=f(mask);a=mag(mask); a=a/(max(a)+eps);
% Independent power/magnitude-only scale-space evidence; NO TS anchor reuse.
win=[3 7 13];sc=zeros(numel(win),numel(a));
for t=1:numel(win),sc(t,:)=smoothdata(a,'gaussian',win(t));end
track=mean(sc,1);pk=find(track(2:end-1)>track(1:end-2) & ...
    track(2:end-1)>=track(3:end))+1;
fallBack=false;
if ~isempty(pk)
    [~,r]=sort(track(pk),'descend');pk=pk(r);
    chosen=[];
    for i=1:numel(pk)
        if isempty(chosen) || all(abs(freq(pk(i))-freq(chosen))>=cfg.EpeakSeparationHz)
            chosen(end+1)=pk(i); %#ok<AGROW>
        end
        if numel(chosen)==2,break;end
    end
else
    chosen=[];
end
if numel(chosen)~=2
    % Honest disclosed fallback; no inspection of held-out EEG.
    fallBack=true;anchors=[cfg.bandHz(1)+8 cfg.bandHz(2)-8];
    boundary=mean(cfg.bandHz);
else
    anchors=sort(freq(chosen));loc=find(freq>=anchors(1) & freq<=anchors(2));
    [~,j]=min(track(loc));boundary=freq(loc(j));
end
boundary=max(cfg.bandHz(1)+1,min(cfg.bandHz(2)-1,boundary));
b=[0,boundary,cfg.residualCutoffHz,cfg.fs/2];
assert(numel(b)==4 && all(diff(b)>0) && all(isfinite(b)));
end

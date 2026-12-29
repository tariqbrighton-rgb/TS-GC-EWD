function p=R04_meanSpectrum(P,ids,ch)
p=reshape(mean(mean(P(ids,ch,:),1),2),1,[]);assert(all(isfinite(p))&&all(p>=0),'Invalid mean PSD');
end
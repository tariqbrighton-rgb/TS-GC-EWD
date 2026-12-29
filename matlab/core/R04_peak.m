function [pk,db,prom,w,n]=R04_peak(f,d,band,ib,threshold)
[pp,loc,width,pr]=R04_findPeaks(f,d,threshold);
mask=R04_bandMask(loc,band,ib);idx=find(mask);n=numel(idx);pk=NaN;db=NaN;prom=NaN;w=NaN;
if n>0,[~,ii]=max(pp(idx));j=idx(ii);pk=loc(j);db=pp(j);prom=pr(j);w=width(j);end
end
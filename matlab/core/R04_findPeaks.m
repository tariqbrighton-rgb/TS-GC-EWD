function [pp,loc,width,pr]=R04_findPeaks(f,d,threshold)
% MATLAB's MinPeakHeight requires a point strictly above the threshold.
% A valid no-peak outcome is not a warning or an error; retain frozen thresholds.
assert(numel(f)==numel(d)&&all(isfinite(f(:)))&&all(isfinite(d(:)))&&all(diff(f(:))>0),'Invalid peak input');
pp=zeros(0,1);loc=pp;width=pp;pr=pp;
if numel(d)<3||~any(d(:)>threshold),return;end
[pp,loc,width,pr]=findpeaks(d(:),f(:),'MinPeakHeight',threshold,'MinPeakProminence',threshold);
end
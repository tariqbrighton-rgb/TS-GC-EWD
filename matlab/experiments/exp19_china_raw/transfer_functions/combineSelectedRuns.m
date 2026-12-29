function [X,y,trialInfo]=combineSelectedRuns(runs,runIDs)
    assert(~isempty(runIDs),'Empty run-ID list.');
    assert(all(ismember(runIDs,0:3)),'Invalid run-ID.');
    X=[]; y=[]; run=[]; originalTrial=[]; globalTrial=[];
    for k=runIDs
        rr=runs(k+1);
        assert(rr.Run==k,'Run structure mismatch.');
        X=cat(1,X,rr.X);
        y=[y;rr.y]; %#ok<AGROW>
        n=numel(rr.y);
        run=[run;repmat(k,n,1)]; %#ok<AGROW>
        originalTrial=[originalTrial;rr.OriginalTrial]; %#ok<AGROW>
        globalTrial=[globalTrial;rr.GlobalTrial]; %#ok<AGROW>
    end
    assert(numel(y)==size(X,1),'Trial label alignment failure.');
    trialInfo=struct('Run',run,'OriginalTrial',originalTrial,...
        'GlobalTrial',globalTrial);
end


% BEGIN shared corrected V3 engine from original executed IV2a pipeline
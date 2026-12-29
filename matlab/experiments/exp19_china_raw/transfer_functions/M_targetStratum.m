function [group,identity]=M_targetStratum(dataset,T)
n=height(T);group=repmat("ALL",n,1);identity=(1:n)';
if ismember('TrialID',T.Properties.VariableNames)
    identity=double(T.TrialID);
end
if strcmp(dataset,'IV2a')
    assert(ismember('Session',T.Properties.VariableNames));
    group=string(T.Session);
    assert(all(ismember(group,["T","E"])));
    identity=double(T.TrialID);
elseif strcmp(dataset,'Netherlands')
    assert(ismember('Run',T.Properties.VariableNames));
    run=double(T.Run);assert(all(ismember(run,0:3)));
    group=repmat("FEEDBACK",n,1);group(run==0)="CALIBRATION";
    identity=double(T.GlobalTrial);
end
end

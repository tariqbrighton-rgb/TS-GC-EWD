function [assign,pred]=F_verifyBaselineRecords(faFile,epFile,trialFile,T,y,cfg)
assign=readtable(faFile,'TextType','string');
pred=readtable(epFile,'TextType','string');
Etrial=readtable(trialFile,'TextType','string');
assert(height(Etrial)==height(T),'F source-trial count differs from E');
assert(isequal(string(Etrial.Properties.VariableNames),string(T.Properties.VariableNames)), ...
    'F trial metadata columns differ from original E.');
for j=1:width(T)
    a=T.(T.Properties.VariableNames{j});b=Etrial.(Etrial.Properties.VariableNames{j});
    assert(isequal(string(a),string(b)), 'F source-trial ordering/metadata differs from E.');
end
n=numel(y);repeats=unique(assign.Repeat(:))';
assert(isequal(repeats,1:10),'F: E baseline not complete 10 repeats');
assert(height(assign)==10*n,'F: expected nTrials x 10 assignments');
for r=1:10
    v=assign(assign.Repeat==r,:);
    [ix,ord]=sort(v.TrialIndex); v=v(ord,:);
    assert(isequal(ix(:),(1:n)') && isequal(v.Label(:),y(:)),'Trial IDs/labels differ');
    expected=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    assert(isequal(v.Fold(:),expected(:)),'Frozen E folds differ from original E seed protocol');
end
p=pred(strcmp(string(pred.Method),'TSGCEWD_FixedK2'),:);
assert(height(p)==n*10,'F: incomplete original TS predictions');
assert(all(ismember(unique(p.PredictedLabel),[1 2])) && ...
    all(ismember(unique(p.TrueLabel),[1 2])));
pred=p;
end

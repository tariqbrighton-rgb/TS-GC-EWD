function assignments=H_makeAssignments(y,cfg)
rows=cell(numel(y)*cfg.numRepeats,4);t=0;
for r=1:cfg.numRepeats
    folds=B_stratifiedFolds(y,cfg.numFolds,cfg.rngSeed+100*r);
    for i=1:numel(y),t=t+1;rows(t,:)={r,i,folds(i),y(i)};end
end
assignments=cell2table(rows,'VariableNames',{'Repeat','TrialIndex','Fold','Label'});
end

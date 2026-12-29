function SUMMARISE_EXPERIMENT_C()
% Analyse participant-average results. Repetitions/folds are NOT subjects.
cfg=EXPERIMENT_C_CONFIG();
allDatasets={'IVa','Chinese','IV2a','Netherlands'};
rows={};
for i=1:numel(allDatasets)
  ds=allDatasets{i};folder=fullfile(cfg.outputRoot,['C_' ds '_FULL']);
  if ~isfile(fullfile(folder,'ALL_SubjectSummary.csv'))
      folder=fullfile(cfg.outputRoot,['C_' ds '_PILOT']);
  end
  f=fullfile(folder,'ALL_SubjectSummary.csv');
  if ~isfile(f),fprintf('Not yet available: %s\n',ds);continue;end
  T=readtable(f,'TextType','string');
  T.Subject=string(T.Subject);T.Method=string(T.Method);
  meth=unique(T.Method);
  for j=1:numel(meth)
    Q=T(T.Method==meth(j),:);
    rows(end+1,:)={string(ds),meth(j),height(Q),mean(Q.MeanBalancedAccuracyPercent), ...
        std(Q.MeanBalancedAccuracyPercent)}; %#ok<AGROW>
  end
end
if isempty(rows),fprintf('No C1 participant results available.\n');return;end
T=cell2table(rows,'VariableNames',{'Dataset','Method','NSubjects',...
    'MeanBalancedAccuracyPercent','SDSubjectsPercent'});
disp(T);
out=fullfile(cfg.outputRoot,'C1_COHORT_SUMMARY_PARTICIPANT_LEVEL.csv');
writetable(T,out);
fprintf('Saved %s\n',out);
end

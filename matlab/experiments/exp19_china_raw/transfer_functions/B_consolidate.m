function B_consolidate(folder)
f=dir(fullfile(folder,'*_folds.csv'));T=table();
for i=1:numel(f),Q=readtable(fullfile(f(i).folder,f(i).name));T=[T;Q];end %#ok<AGROW>
if isempty(T),return;end
B_writeComplete(T,fullfile(folder,'ALL_FoldResults.csv'));
subj=unique(string(T.Subject));mtd=unique(string(T.Method));rows={};
for i=1:numel(subj)
 for j=1:numel(mtd)
  s=T(string(T.Subject)==subj(i) & string(T.Method)==mtd(j),:);
  if isempty(s),continue;end
  rows(end+1,:)={char(subj(i)),char(mtd(j)),mean(s.BalancedAccuracyPercent),...
      mean(s.AccuracyPercent),mean(s.MacroF1Percent),mean(s.Kappa),height(s)}; %#ok<AGROW>
 end
end
B_writeComplete(cell2table(rows,'VariableNames',{'Subject','Method','MeanBalancedAccuracyPercent',...
 'MeanAccuracyPercent','MeanMacroF1Percent','MeanKappa','NFolds'}),fullfile(folder,'ALL_SubjectSummary.csv'));
end

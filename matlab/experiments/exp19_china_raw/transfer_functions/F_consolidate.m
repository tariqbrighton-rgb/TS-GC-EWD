function F_consolidate(outDir)
files=dir(fullfile(outDir,'*_F_subject_summary.csv'));
if isempty(files),return;end
parts=cell(numel(files),1);
for j=1:numel(files),parts{j}=readtable(fullfile(files(j).folder,files(j).name),'TextType','string');end
T=vertcat(parts{:});
F_writeComplete(T,fullfile(outDir,'ALL_F_subject_summary.csv'));
fprintf('Saved %d F subject summary rows: %s\n',height(T),outDir);
end

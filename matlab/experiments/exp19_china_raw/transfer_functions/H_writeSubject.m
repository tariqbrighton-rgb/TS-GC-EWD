function H_writeSubject(root,ds,sid,tag,ft,pt,pm,sub,cfg)
outDir=fullfile(root,['H_' ds '_' tag]);if ~isfolder(outDir),mkdir(outDir);end
stem=[ds '_' sid];flag=fullfile(outDir,[stem '_H_complete.flag']);
lock=fullfile(outDir,'H_configuration.mat');
if isfile(lock)
    L=load(lock,'cfg');assert(isequaln(L.cfg,cfg),'Output contains a different configuration.');
else
    save(lock,'cfg');
end
F_writeComplete(ft,fullfile(outDir,[stem '_H_folds.csv']));
F_writeComplete(pt,fullfile(outDir,[stem '_H_predictions.csv']));
F_writeComplete(pm,fullfile(outDir,[stem '_H_permutations.csv']));
F_writeComplete(sub,fullfile(outDir,[stem '_H_subject_summary.csv']));
fid=fopen(flag,'w');assert(fid>0);fprintf(fid,'H complete %s\n',datestr(now));fclose(fid);
fprintf('Saved %s; mean adaptive BA %.2f%%\n',stem,sub.MeanBA(1));
end

function [X,y,Q]=M_loadSource(dataset,ids,cfg)
X=[];y=[];rows=cell(numel(ids),6);
for j=1:numel(ids)
    [xx,yy,fs,T]=B_load(cfg,dataset,ids{j});
    [xx,yy,T]=B_commonPreprocess(xx,yy,fs,T,cfg);
    assert(numel(unique(yy))==2,'Source subject %s missing class',ids{j});
    X=cat(1,X,xx);y=[y;double(yy(:))]; %#ok<AGROW>
    rows(j,:)={string(dataset),string(ids{j}),numel(yy),nnz(yy==1), ...
        nnz(yy==2),fs};
    fprintf('  loaded source %-12s %s: %d trials\n',dataset,ids{j},numel(yy));
end
Q=cell2table(rows,'VariableNames',{'SourceDataset','SourceSubject', ...
    'NTrials','NLeft','NRight','OriginalSampleRate'});
assert(size(X,1)==numel(y) && size(X,2)==7 && size(X,3)==300);
end

function idx=B_findCommon(raw,wanted,where)
idx=zeros(1,numel(wanted));
for i=1:numel(wanted)
    h=find(strcmpi(raw,wanted{i}));assert(numel(h)==1,'Expected unique electrode %s in %s',wanted{i},where);idx(i)=h;
end
fprintf('%s verified common EEG montage: %s\n',where,strjoin(wanted,', '));
end

% BEGIN provenance-preserved source loaders with explicit harmonised QC edits
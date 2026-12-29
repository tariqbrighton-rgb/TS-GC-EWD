function ids=M_chineseIDs(cfg)
f=dir(fullfile(cfg.paths.Chinese,'S*_MI_left_right_clean.mat'));
ids=cellfun(@(q)regexprep(q,'_MI_left_right_clean.mat$',''), ...
    {f.name},'UniformOutput',false);
ids=sort(ids);
end

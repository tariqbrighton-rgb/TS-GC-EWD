function items=B_subjectList(cfg,ds,pilot)
switch ds
    case 'IVa', items={'aa','al','av','aw','ay'};
    case 'Chinese'
        ff=dir(fullfile(cfg.paths.Chinese,'S*_MI_left_right_clean.mat'));
        assert(~isempty(ff),'No Chinese V3 clean-subject MAT files in %s',cfg.paths.Chinese);
        names=sort({ff.name});items=cellfun(@(s)regexprep(s,'_MI_left_right_clean.mat$',''),names,'UniformOutput',false);
        if ~pilot,assert(numel(items)==25,'Expected 25 clean Chinese subjects; found %d',numel(items));end
    case 'IV2a', items=arrayfun(@(i)sprintf('A%02d',i),1:9,'UniformOutput',false);
    case 'Netherlands',items=arrayfun(@num2str,1:55,'UniformOutput',false);
end
if pilot,items=items(1);end
end

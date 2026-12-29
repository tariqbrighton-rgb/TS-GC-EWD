function M_preflight(cfg)
assert(exist('fitclinear','file')==2 && exist('edfread','file')==2 && ...
    exist('sopen','file')==2,'MATLAB Stats/EDF/BioSig requirements missing');
assert(isfolder(cfg.paths.Chinese) && isfolder(cfg.paths.IV2a) && ...
    isfolder(cfg.paths.Netherlands) && isfolder(cfg.paths.IV2aLabels), ...
    'Missing one or more cohort folders; run the previous M0 checks');
ids=M_chineseIDs(cfg);
assert(numel(ids)==25,'Expected exactly 25 locally available Chinese files');
allpublished=arrayfun(@(z)sprintf('S%d',z),[201:206,208:217,219:230], ...
    'UniformOutput',false);
assert(numel(allpublished)==28,'Published cohort ID list length mismatch');
missing=setdiff(allpublished,ids);
assert(isequal(sort(missing),sort({'S216','S229','S230'})), ...
    'Chinese cohort changed; investigate BEFORE transfer');
assert(isequal(cfg.commonChannels,{'FC1','FC2','C3','Cz','C4','CP1','CP2'}), ...
    'Seven-channel transfer montage contract changed');
for a=1:9
    sid=sprintf('A%02d',a);
    assert(isfile(fullfile(cfg.paths.IV2a,[sid 'T.gdf'])) && ...
        isfile(fullfile(cfg.paths.IV2a,[sid 'E.gdf'])) && ...
        isfile(fullfile(cfg.paths.IV2aLabels,[sid 'E.mat'])), ...
        'Missing mandatory IV2a recording/official label for %s',sid);
end
fprintf('\n===== M PREFLIGHT: SOURCE/TARGET INPUTS PRESENT =====\n');
fprintf('Chinese: %d subjects (unavailable S216 S229 S230), 25 analysed.\n',numel(ids));
fprintf('Austrian: 9 official T/E GDF recording pairs + E label files.\n');
fprintf('Netherlands: %s\n',cfg.paths.Netherlands);
fprintf('Harmonisation: seven electrodes, 100Hz, 4-40Hz, 0.5-3.5s.\n');
fprintf('CAVEAT: physical reference/montage, individual Chinese source cues not independently replayed.\n');
end

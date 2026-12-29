function B_setupBioSig(cfg)
% Restore ONLY the BioSig dependencies required for GDF reading.
% Never addpath(genpath(BioSig)): its Octave compatibility files shadow
% MATLAB built-ins (filter, all, numel, etc.).
if ~isfield(cfg.paths,'BioSig'), return; end
root=cfg.paths.BioSig;
if ~isfolder(root)
    warning('BioSig folder does not exist: %s',root);
    return;
end

if isempty(which('sload'))
    hits=dir(fullfile(root,'**','sload.m'));
    if isempty(hits)
        warning('Cannot find sload.m under %s',root);
    else
        folders={hits.folder};
        preferred=find(contains(lower(string(folders)),'t200_fileaccess'),1,'first');
        if isempty(preferred),preferred=1;end
        addpath(hits(preferred).folder);
        fprintf('BioSig sload ready (targeted path): %s\n',which('sload'));
    end
end

% sload->sread calls rs(samples,sourceSPR,targetSPR). The Windows
% BioSig C++ distribution may supply sload.m without adding its helper
% functions. Find the OFFICIAL rs.m first; never modify its source.
if isempty(which('rs'))
    rsHits=dir(fullfile(root,'**','rs.m'));
    if ~isempty(rsHits)
        folders={rsHits.folder};
        preferred=find(contains(lower(string(folders)),'t200_fileaccess'),1,'first');
        if isempty(preferred),preferred=1;end
        addpath(rsHits(preferred).folder);
        fprintf('BioSig original rs found: %s\n',which('rs'));
    end
end

% For data with equal source/destination samples-per-record, rs is an
% identity. The bundled safety shim ONLY supports this case; it refuses
% unequal-rate channels instead of silently resampling EEG incorrectly.
if isempty(which('rs'))
    shimDir=fullfile(fileparts(mfilename('fullpath')),'BIOSIG_RS_EQUALRATE_SHIM');
    assert(isfile(fullfile(shimDir,'rs.m')), ...
        'BioSig original rs missing and controlled shim not found.');
    addpath(shimDir);
    fprintf(['BioSig original rs.m not found. Activated EQUAL-RATE-ONLY ' ...
        'rs shim; any unequal-rate channel will STOP with an error.\n']);
end
assert(~isempty(which('rs')),'BioSig resampling helper rs remains unavailable');
end

 

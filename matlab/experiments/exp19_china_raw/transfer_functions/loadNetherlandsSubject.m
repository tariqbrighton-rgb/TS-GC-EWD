function [runs,qcRows]=loadNetherlandsSubject(sid,cfg)
    % One EEG file and events file per run; BIDS sample columns are
    % zero-based. Records in MATLAB EDF timetables must be concatenated
    % IN CHRONOLOGICAL RECORD ORDER, never column-major.
    subject=sprintf('sub-%d',sid);
    eegDir=fullfile(cfg.dataDir,subject,'ses-0','eeg');
    assert(isfolder(eegDir),'No EEG folder: %s',eegDir);
    fs=cfg.fsExpected;
    offset=round(cfg.epochStartSec*fs);
    nT=round((cfg.epochEndSec-cfg.epochStartSec)*fs);
    expectedLabels=["F3","Fz","F4","FC5","FC1","FC2","FC6",...
        "T7","C3","C4","Cz","T8","CP5","CP1","CP2","CP6"];
    runs=repmat(struct('X',[],'y',[],'Run',[],'OriginalTrial',[],...
        'GlobalTrial',[]),1,4);
    qcRows={};
    for ri=1:4
        runID=ri-1;
        match=dir(fullfile(eegDir,sprintf('*_run-%d_eeg.edf',runID)));
        assert(numel(match)==1,...
            'Expected precisely one run-%d EDF in %s, found %d.',...
            runID,eegDir,numel(match));
        edfFile=fullfile(match(1).folder,match(1).name);
        eventsFile=strrep(edfFile,'_eeg.edf','_events.tsv');
        assert(isfile(eventsFile),'Events file missing: %s',eventsFile);

        info=edfinfo(edfFile);
        lbls=strtrim(string(info.SignalLabels(:))');
        assert(numel(lbls)==cfg.nEEG,'Expected %d EEG channels.',cfg.nEEG);
        assert(isequal(upper(lbls),upper(expectedLabels)),...
            'Unexpected montage or channel order in %s.',edfFile);
        fsPerChannel=double(info.NumSamples(:))./seconds(info.DataRecordDuration);
        assert(all(abs(fsPerChannel-fs)<1e-5),'EDF sampling-rate mismatch.');

        TT=edfread(edfFile);
        nColumns=numel(TT.Properties.VariableNames);
        assert(nColumns==cfg.nEEG,'EDF data: expected %d channels, got %d.',...
            cfg.nEEG,nColumns);

        % Critical: enforce sample order across EDF data records.
        X=[];
        for c=1:cfg.nEEG
            seg=TT{:,c};
            if iscell(seg)
                chunk=cellfun(@(q)double(q(:)),seg,'UniformOutput',false);
                sig=vertcat(chunk{:});
            elseif isnumeric(seg)
                if size(seg,1)==height(TT) && size(seg,2)>1
                    sig=reshape(double(seg.'),[],1);
                else
                    sig=double(seg(:));
                end
            else
                error('Unsupported EDF timetable channel representation.');
            end
            if c==1, X=zeros(numel(sig),cfg.nEEG); end
            assert(numel(sig)==size(X,1),'EDF channel lengths differ.');
            X(:,c)=sig;
        end
        clear TT;

        E=readtable(eventsFile,'FileType','text','Delimiter','\t');
        assert(all(ismember({'onset','trial_type','sample'},E.Properties.VariableNames)),...
            'Missing required event columns.');
        types=string(E.trial_type);
        mask=(types=="left_hand") | (types=="right_hand");
        typeTrial=types(mask);
        sample0=double(E.sample(mask));
        onset=double(E.onset(mask));
        edge0=double(E.sample(types=="EDGE boundary"));
        nCand=numel(sample0);

        if cfg.requireEachRun40Trials
            assert(nCand==40 && sum(typeTrial=="left_hand")==20 && ...
                sum(typeTrial=="right_hand")==20,...
                'Run %d of %s has unexpected cues or class counts.',runID,subject);
        end
        assert(all(isfinite(sample0)) && all(diff(sample0)>0),...
            'Invalid cue-sample order.');
        assert(all(abs(onset*fs-sample0)<=1.1),...
            'BIDS event onset/sample alignment mismatch.');
        yCand=ones(nCand,1);
        yCand(typeTrial=="right_hand")=2;

        Xi=zeros(0,cfg.nEEG,nT);
        labels=zeros(0,1);
        origIDs=zeros(0,1);
        globIDs=zeros(0,1);
        nDropped=0;
        for ti=1:nCand
            id0=sample0(ti);
            first0=id0+offset;
            last0=first0+nT-1;
            first=first0+1; last=last0+1;  % convert to MATLAB indexing
            if cfg.epochEndSec <= 0
                % NO samples at/after the target imagery cue in the control.
                assert(last0<id0, ...
                    'Pre-cue negative-control epoch reaches target cue.');
            end
            crossedEdge=any(edge0>=first0 & edge0<=last0);
            validBounds=first>=1 && last<=size(X,1);
            nBad=NaN;
            status='keep';
            if ~validBounds
                status='out_of_range';
                nDropped=nDropped+1;
            elseif crossedEdge
                status='boundary_crossing';
                nDropped=nDropped+1;
            else
                epoch=double(X(first:last,:))';  % channel x time
                nBad=nnz(~isfinite(epoch(cfg.commonIndexNL,:))); % harmonised common-montage QC
                if nBad>0
                    status='nonfinite';
                    nDropped=nDropped+1;
                else
                    if cfg.removeEpochMean
                        epoch=epoch-mean(epoch,2);
                    end
                    Ni=size(Xi,1)+1;
                    Xi(Ni,:,:)=reshape(epoch,[1 cfg.nEEG nT]); %#ok<AGROW>
                    labels(Ni,1)=yCand(ti); %#ok<AGROW>
                    origIDs(Ni,1)=ti; %#ok<AGROW>
                    globIDs(Ni,1)=runID*40+ti; %#ok<AGROW>
                end
            end
            qcRows(end+1,:)={subject,runID,ti,runID*40+ti,...
                yCand(ti),sample0(ti),status,nBad,double(crossedEdge)}; %#ok<AGROW>
        end
        if nCand>0 && nDropped/nCand>cfg.warnIfQCdropFractionExceeds
            warning('%s Run %d: %.1f%% of candidate trials discarded.',...
                subject,runID,100*nDropped/nCand);
        end
        assert(numel(labels)>=4 && numel(unique(labels))==2,...
            'Run %d contains too few clean trials or an empty class.',runID);
        runs(ri)=struct('X',Xi,'y',labels,'Run',runID,...
            'OriginalTrial',origIDs,'GlobalTrial',globIDs);
    end
end

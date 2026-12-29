function [Xtrain,yTrain,Xtest,yTest,keptTestIDs,info,fs] = loadIV2aBinary(subject,cfg)
    % Load BioSig GDFs and align official labels in original trial order.
    % Deterministic unsupervised QC: exclude any artifact-clean binary trial
    % whose required 22-channel EEG epoch contains even one NaN/Inf.
    % Never interpolate/zero-fill missing measurements. Preserve trial IDs.
    trainFile=fullfile(cfg.dataDir,[subject 'T.gdf']);
    testFile=fullfile(cfg.dataDir,[subject 'E.gdf']);
    labFile=fullfile(cfg.labelDir,[subject 'E.mat']);
    assert(isfile(trainFile) && isfile(testFile) && isfile(labFile), ...
        'Missing GDF recording or official evaluation label MAT for %s',subject);
    [rawTrain,Htrain]=sload(trainFile);
    [rawTest,Htest]=sload(testFile);
    if isfield(Htrain,'Label')
        names=B_normalizeLabels(Htrain.Label);
        names=regexprep(names,'^EEG[-_ ]*','');
        if numel(names)>=cfg.nEEG
            if all(ismember(upper(string(cfg.iv2aChannels)),names(1:cfg.nEEG)))
                assert(isequal(names(1:cfg.nEEG),upper(string(cfg.iv2aChannels(:)))),'IV2a unexpected physical electrode order');
            else
                warning('IV2a GDF channel names are not standard anatomical labels; confirm official 22-electrode indexing independently.');
            end
        end
    end
    fs=double(Htrain.SampleRate);
    assert(fs==cfg.fsExpected && double(Htest.SampleRate)==fs, ...
        'Unexpected sampling frequency for %s',subject);
    assert(size(rawTrain,2)>=cfg.nEEG && size(rawTest,2)>=cfg.nEEG, ...
        'Unexpected EEG channel count in %s',subject);

    trainType=double(Htrain.EVENT.TYP(:));
    trainPos=double(Htrain.EVENT.POS(:));
    testType=double(Htest.EVENT.TYP(:));
    testPos=double(Htest.EVENT.POS(:));
    idxTrain=ismember(trainType,[769 770 771 772]);
    idxTest=testType==783;
    posTrain=trainPos(idxTrain);
    posTest=testPos(idxTest);
    yTrainAll=trainType(idxTrain)-768;
    Lab=load(labFile);
    assert(isfield(Lab,'classlabel'),'Evaluation classlabel not found.');
    yTestAll=double(Lab.classlabel(:));
    duplicateLabelFile=fullfile(cfg.dataDir,[subject 'E.mat']);
    if isfile(duplicateLabelFile)
        alternate=load(duplicateLabelFile);
        if isfield(alternate,'classlabel')
            assert(isequaln(double(alternate.classlabel(:)),yTestAll), ...
                ['Conflicting AxxE.mat label copies for %s. ' ...
                 'Review official label provenance before processing.'],subject);
        end
    end
    assert(numel(posTrain)==288 && numel(posTest)==288 && numel(yTestAll)==288, ...
        'Incorrect cue-to-label count in %s',subject);
    assert(all(diff(posTrain)>0)&&all(diff(posTest)>0), ...
        'Events not in chronological order in %s',subject);
    assert(all(ismember(yTrainAll,1:4))&&all(ismember(yTestAll,1:4)), ...
        'Unexpected MI labels in %s',subject);
    assert(isfield(Htrain,'ArtifactSelection') && isfield(Htest,'ArtifactSelection'), ...
        'Missing artifact flags for %s. Do not silently ignore.',subject);
    artTrain=double(Htrain.ArtifactSelection(:));
    artTest=double(Htest.ArtifactSelection(:));
    assert(numel(artTrain)==288 && numel(artTest)==288, ...
        'Artifact flag length mismatch in %s',subject);
    assert(all(ismember(artTrain,[0 1]))&&all(ismember(artTest,[0 1])), ...
        'Unexpected artifact flag values in %s',subject);

    nTime=round((cfg.epochEndSec-cfg.epochStartSec)*fs);
    startOffset=round(cfg.epochStartSec*fs);

    % Every original trial appears once in EpochQC (even other classes).
    Q=cell(576,8);
    for j=1:288
        Q(j,:)={subject,'T',j,yTrainAll(j),artTrain(j),'OtherClass',NaN,NaN};
        Q(j+288,:)={subject,'E',j,yTestAll(j),artTest(j),'OtherClass',NaN,NaN};
        if ismember(yTrainAll(j),[1 2]) && artTrain(j)~=0
            Q(j,6)={'ArtifactFlagged'};
        end
        if ismember(yTestAll(j),[1 2]) && artTest(j)~=0
            Q(j+288,6)={'ArtifactFlagged'};
        end
    end

    chosenTrain=find(ismember(yTrainAll,[1 2]) & artTrain==0);
    chosenTest=find(ismember(yTestAll,[1 2]) & artTest==0);
    Xtrain=zeros(numel(chosenTrain),cfg.nEEG,nTime);
    Xtest=zeros(numel(chosenTest),cfg.nEEG,nTime);
    trainGood=false(numel(chosenTrain),1);
    testGood=false(numel(chosenTest),1);

    for ii=1:numel(chosenTrain)
        trialID=chosenTrain(ii);
        idx=posTrain(trialID)+startOffset+(0:nTime-1);
        assert(idx(1)>=1 && idx(end)<=size(rawTrain,1), ...
            '%s T trial %d epoch out of range.',subject,trialID);
        Xi=double(rawTrain(idx,1:cfg.nEEG))';
        bad=~isfinite(Xi(cfg.commonIndexIV2a,:)); % harmonised common-montage QC ONLY
        if any(bad(:))
            Q(trialID,6:8)={'DroppedNonfinite',nnz(bad),nnz(any(bad,2))};
            continue;
        end
        trainGood(ii)=true;
        Q(trialID,6:8)={'Kept',0,0};
        Xtrain(ii,:,:)=Xi-mean(Xi,2);
    end
    for ii=1:numel(chosenTest)
        trialID=chosenTest(ii);
        idx=posTest(trialID)+startOffset+(0:nTime-1);
        assert(idx(1)>=1 && idx(end)<=size(rawTest,1), ...
            '%s E trial %d epoch out of range.',subject,trialID);
        Xi=double(rawTest(idx,1:cfg.nEEG))';
        bad=~isfinite(Xi(cfg.commonIndexIV2a,:)); % harmonised common-montage QC ONLY
        if any(bad(:))
            Q(trialID+288,6:8)={'DroppedNonfinite',nnz(bad),nnz(any(bad,2))};
            continue;
        end
        testGood(ii)=true;
        Q(trialID+288,6:8)={'Kept',0,0};
        Xtest(ii,:,:)=Xi-mean(Xi,2);
    end
    clear rawTrain rawTest

    Xtrain=Xtrain(trainGood,:,:);
    Xtest=Xtest(testGood,:,:);
    chosenTrain=chosenTrain(trainGood);
    chosenTest=chosenTest(testGood);
    yTrain=yTrainAll(chosenTrain);
    yTest=yTestAll(chosenTest);
    keptTestIDs=chosenTest(:);

    assert(numel(unique(yTrain))==2 && numel(unique(yTest))==2, ...
        'Binary classes missing after quality control in %s',subject);
    assert(numel(yTrain)==size(Xtrain,1) && numel(yTest)==size(Xtest,1), ...
        'Label-epoch alignment failure in %s',subject);
    assert(all(isfinite(Xtrain(:,cfg.commonIndexIV2a,:)),'all') && ...
           all(isfinite(Xtest(:,cfg.commonIndexIV2a,:)),'all'), ...
        'Nonfinite data remained after QC in %s',subject);

    trainDropped=sum(~trainGood);
    testDropped=sum(~testGood);
    trainFrac=trainDropped/max(1,numel(trainGood));
    testFrac=testDropped/max(1,numel(testGood));
    if trainFrac>cfg.warnIfNonfiniteDropFractionExceeds || ...
            testFrac>cfg.warnIfNonfiniteDropFractionExceeds
        warning(['%s nonfinite drop fraction T=%.1f%% E=%.1f%% exceeds ' ...
            'QC threshold; review EpochQC.csv BEFORE interpreting results.'], ...
            subject,100*trainFrac,100*testFrac);
    end
    info=struct('TrainAll',288,'TestAll',288, ...
        'TrainCleanBinary',numel(yTrain), ...
        'TestCleanBinary',numel(yTest), ...
        'TrainArtifactCount',sum(artTrain), ...
        'TestArtifactCount',sum(artTest), ...
        'TrainBinaryArtifactCleanBeforeFinite',numel(trainGood), ...
        'TestBinaryArtifactCleanBeforeFinite',numel(testGood), ...
        'TrainNonfiniteDropped',trainDropped, ...
        'TestNonfiniteDropped',testDropped, ...
        'TrainOriginalIDs',chosenTrain(:),'TestOriginalIDs',chosenTest(:), ...
        'QCRows',{Q});
end


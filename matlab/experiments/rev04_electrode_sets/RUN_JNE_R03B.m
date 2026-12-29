function out=RUN_JNE_R03B(method,dataset,pathOverrides)
% R03B: full iterative comparator stage only; reuse matched archived Common7.
% The original core runner is not altered.
if nargin<1||isempty(method),method='MVMD';end
if nargin<2||isempty(dataset),dataset='all';end
if nargin<3||isempty(pathOverrides),pathOverrides=struct();end
method=upper(char(method));assert(ismember(method,{'MEMD','MVMD'}),'Choose MEMD or MVMD');
mode='full';stage='iterative';
% R03: controlled montage study. First execute pilot/core only.
% out=RUN_JNE_R03('pilot','all',paths);
% Independent comparator stage after review: stage='iterative'.
% Full runs only after approval; no parameter optimisation.
mode=lower(char(mode));dataset=char(dataset);stage=lower(char(stage));
assert(ismember(mode,{'pilot','full'}),'Use pilot or full');
assert(ismember(stage,{'core','iterative'}),'Use core or iterative');
names={'Chinese','IV2a','IVa','Netherlands'};
assert(strcmpi(dataset,'all')||any(strcmpi(dataset,names)),'Unknown dataset');
root=fileparts(mfilename('fullpath'));
cfg=EXPERIMENT_B_CONFIG();
% Default data folders, if no override is supplied.
base=getenv('TSGCEWD_DATA');assert(~isempty(base),'Set TSGCEWD_DATA to the data folder (docs/03_data.md)');
harm=base;
if isfolder(harm)
    cfg.paths.Chinese=fullfile(harm,'Chinese_Data');
    cfg.paths.IVa=fullfile(harm,'IVa_Data');
    cfg.paths.IV2a=fullfile(harm,'IV2a_Data','EEG_BCI_IV_2a');
    cfg.paths.IV2aLabels=fullfile(harm,'IV2a_Data','true_labels');
    cfg.paths.Netherlands=fullfile(harm,'Netherlands_Data');
    cfg.paths.BioSig=fullfile(base,'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit');
end
ov=fieldnames(pathOverrides);
for ii=1:numel(ov)
    assert(isfield(cfg.paths,ov{ii}),'Unknown path override: %s',ov{ii});
    cfg.paths.(ov{ii})=char(pathOverrides.(ov{ii}));
end
if strcmpi(dataset,'all'),selected=names;else,selected=names(strcmpi(dataset,names));end
if strcmp(mode,'pilot'),cfg.numRepeats=1;end
% Frozen original Experiment E comparator settings.
cfg.EfixedK=2;cfg.EmemdDirections=64;cfg.EmvmdAlpha=2000;cfg.EmvmdTau=0;
cfg.EmvmdDC=0;cfg.EmvmdInit=1;cfg.EmvmdTol=1e-7;cfg.EpeakSeparationHz=4;
if any(strcmp(selected,'IV2a'))
    assert(isfolder(cfg.paths.IV2aLabels),'Missing Austrian evaluation labels');
    B_setupBioSig(cfg);
    assert(strcmpi(which('sload'),fullfile(cfg.paths.BioSig,'share','matlab','t200_FileAccess','sload.m')),'Unexpected BioSig sload on path; use the R02 path fix');
end
assert(startsWith(which('datestr'),matlabroot,'IgnoreCase',true),'MATLAB path conflict: datestr is shadowed. Restore MATLAB path before running.');
assert(~isempty(which('fitclinear'))&&~isempty(which('resample'))&&~isempty(which('filtfilt')),'Missing Statistics or Signal Processing toolbox');
if any(strcmp(selected,'Netherlands')),assert(~isempty(which('edfread'))&&~isempty(which('edfinfo')),'MATLAB EDF functions required');end
for ii=1:numel(selected),assert(isfolder(cfg.paths.(selected{ii})),'Dataset path missing: %s',cfg.paths.(selected{ii}));end
if strcmp(stage,'iterative')
    third=fullfile(root,'THIRD_PARTY');addpath(third,'-begin');
    assert(strcmpi(which('memd'),fullfile(third,'memd.m'))&&strcmpi(which('MVMD_new'),fullfile(third,'MVMD_new.m')),'Incorrect comparator source on MATLAB path');
end
% R03 manifest import fix: subject identifiers must never be inferred as numeric.
% The archived CSV contains both S201/A01/aa and numeric Netherlands IDs.
S=R03_readSubjects(fullfile(root,'SUBJECTS.csv'));
M=readtable(fullfile(root,'MONTAGES.csv'),'TextType','string');
subjectKeys=S.Dataset+"_"+S.Subject;
assert(height(S)==94&&numel(unique(subjectKeys))==94,'Archived subject manifest is incomplete: %d rows, %d unique keys',height(S),numel(unique(subjectKeys)));
fprintf('Archived subject manifest verified: %d rows, %d unique keys.\n',height(S),numel(unique(subjectKeys)));
counts=[25 9 5 55];pilotIDs={{'S201','S202'},{'A01'},{'aa'},{'1'}};
for ii=1:numel(names)
    assert(nnz(string(S.Dataset)==names{ii})==counts(ii),'Wrong subject count for %s',names{ii});
end
coreMethods={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','PSD_K2','MEWT'};
iterMethods={'MEMD','MVMD'};
methods={method};
out=fullfile(root,['R03_FULL_ITERATIVE_' method '_' dataset '_RESUMABLE']);
cacheRoot=fullfile(root,'R03B_LOCAL_CHECKPOINTS',[method '_' dataset]);
maskFile=fullfile(root,'R03B_VERIFIED_CORE_MASK.csv');
assert(isfile(maskFile),'Missing verified core mask; extract both R03B files into the original R03 folder');
opts=detectImportOptions(maskFile);opts=setvartype(opts,{'Dataset','Subject'},'string');
Q=readtable(maskFile,opts);
assert(numel(unique(Q.Dataset+"_"+Q.Subject))==94,'Incomplete core QC manifest');
signature={fileread([mfilename('fullpath') '.m']),fileread(fullfile(root,'EXPERIMENT_B_CONFIG.m')), ...
    fileread(fullfile(root,'THIRD_PARTY','memd.m')),fileread(fullfile(root,'THIRD_PARTY','MVMD_new.m')), ...
    fileread(maskFile),fileread(fullfile(root,'MONTAGES.csv')),fileread(fullfile(root,'SUBJECTS.csv')),version,computer,cfg};
signatureFile=fullfile(out,'R03B_SIGNATURE.mat');
if isfolder(out)
    assert(isfile(signatureFile),'Existing output has no checkpoint signature; do not overwrite');
    oldSignature=load(signatureFile,'signature');
    assert(isequaln(oldSignature.signature,signature),'Source, configuration or environment changed; do not mix outputs');
else
    mkdir(out);save(signatureFile,'signature','-v7');
end
if isfile(fullfile(out,'SUCCESS.txt'))
    fprintf('Already complete. Upload existing folder: %s\n',out);return;
end
if ~isfolder(cacheRoot),mkdir(cacheRoot);end
diary(fullfile(out,'RUN_LOG.txt'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
save(fullfile(out,'LOCKED_CONFIG.mat'),'cfg','mode','dataset','stage','pathOverrides');
copyfile(fullfile(root,'MONTAGES.csv'),fullfile(out,'MONTAGES.csv'));
copyfile(fullfile(root,'SUBJECTS.csv'),fullfile(out,'SUBJECTS.csv'));
fid=fopen(fullfile(out,'ENVIRONMENT.txt'),'w');fprintf(fid,'%s\n%s\n',version,computer);fclose(fid);
completed=cell(0,8);availability=cell(0,6);qcSummary=cell(0,7);reused=cell(0,6);
try
    % Preflight all archive records for every selected subject before computation.
    for ni=1:numel(selected)
        ds=selected{ni};list=R03_ids(S,ds,mode,pilotIDs,names);
        for si=1:numel(list)
            refdir=fullfile(root,'references',[ds '_' list{si}]);
            for f={'fold_assignments.csv','included_trials.csv','folds.csv','predictions.csv','diagnostics.csv'}
                assert(isfile(fullfile(refdir,f{1})),'Archive missing: %s %s %s',ds,list{si},f{1});
            end
        end
    end
    for ni=1:numel(selected)
        ds=selected{ni};list=R03_ids(S,ds,mode,pilotIDs,names);
        for si=1:numel(list)
            sid=list{si};name=[ds '_' sid];fprintf('\nR03 %s %s %s (%d/%d)\n',stage,ds,sid,si,numel(list));
            refdir=fullfile(root,'references',name);
            A=readtable(fullfile(refdir,'fold_assignments.csv'),'TextType','string');
            T0=readtable(fullfile(refdir,'included_trials.csv'),'TextType','string');
            F0=readtable(fullfile(refdir,'folds.csv'),'TextType','string');
            P0=readtable(fullfile(refdir,'predictions.csv'),'TextType','string');
            D0=readtable(fullfile(refdir,'diagnostics.csv'),'TextType','string');
            [raw,y,fs,T,labels]=R03_load(cfg,ds,sid);
            y=double(y(:));N=numel(y);labels=upper(strtrim(string(labels(:))));
            assert(isequal(T.Properties.VariableNames,T0.Properties.VariableNames)&&height(T)==height(T0),'Original included-trial table mismatch: %s',name);
            for j=1:width(T)
                col=T.Properties.VariableNames{j};assert(isequal(string(T.(col)),string(T0.(col))),'Original trial identity mismatch: %s %s',name,col);
            end
            assert(size(raw,1)==N&&numel(labels)==size(raw,2)&&numel(unique(labels))==numel(labels),'Data/labels mismatch');
            % All channel labels must match the prespecified sample-derived full montage.
            [montages,indices]=R03_montages(M,ds,labels);
            assert(strcmp(montages{1},'Common7'),'Common montage must be first');
            assert(isequal(upper(string(cfg.commonChannels(:))),labels(indices{1}(:))),'Common electrode definition changed');
            for rr=1:10
                aa=sortrows(A(A.Repeat==rr,:),'TrialIndex');
                assert(height(aa)==N&&isequal(aa.TrialIndex(:),(1:N)')&&isequal(aa.Label(:),y),'Archived trial/fold labels changed: %s',name);
                assert(all(ismember(aa.Fold,1:5)),'Invalid archived fold ID');
            end
            % The complete-case mask is fixed without labels or scores; apply to ALL montages.
            bad=~isfinite(raw);badChannels=reshape(any(bad,3),N,numel(labels));
            keep=~any(badChannels,2);allids=(1:N)';pairids=find(keep);
            assert(all(isfinite(raw(:,indices{1},:)),'all'),'Historical common montage contains nonfinite samples');
            qm=sortrows(Q(Q.Dataset==string(ds)&Q.Subject==string(sid),:),'ArchivedTrialIndex');
            assert(height(qm)==N&&isequal(qm.ArchivedTrialIndex(:),allids)&& ...
                isequal(logical(qm.PairedKeep(:)),keep)&&isequal(qm.NonfiniteChannelCount(:),sum(badChannels,2)), ...
                'Current trial mask differs from audited core: %s',name);
            sd=fullfile(out,name);mkdir(sd);
            writetable(T,fullfile(sd,'archived_included_trials.csv'));
            Awrite=A(A.Repeat<=cfg.numRepeats,:);writetable(Awrite,fullfile(sd,'archived_fold_assignments.csv'));
            qct=table(allids,keep,sum(badChannels,2),'VariableNames',{'ArchivedTrialIndex','PairedKeep','NonfiniteChannelCount'});
            writetable(qct,fullfile(sd,'PAIRED_TRIAL_MASK.csv'));
            qcchan=table(labels,sum(badChannels,1)','VariableNames',{'Electrode','NonfiniteTrialCount'});writetable(qcchan,fullfile(sd,'CHANNEL_QC.csv'));
            qcSummary(end+1,:)={ds,sid,N,numel(pairids),N-numel(pairids),nnz(keep&y==1),nnz(keep&y==2)}; %#ok<AGROW>
            B_writeComplete(cell2table(qcSummary,'VariableNames',{'Dataset','Subject','ArchivedTrials','PairedTrials','DroppedForFullMontage','PairedClass1','PairedClass2'}),fullfile(out,'QC_SUMMARY.csv'));
            clear bad badChannels;
            % Verify every selected archived fold remains usable after complete-case masking.
            R03_checkFolds(A,y,pairids,cfg,name);
            % Reuse the original full 7-channel result ONLY for an identical trial set.
            % The 6 reduced-trial Austrian participants get a NEW paired Common7 run.
            if all(keep)
                [rf,rp]=R03_reuse7(F0,P0,A,y,method,cfg);
                rf=addvars(rf,repmat(string(ds),height(rf),1),repmat(string(sid),height(rf),1),'Before',1,'NewVariableNames',{'Dataset','Subject'});
                rp=addvars(rp,repmat(string(ds),height(rp),1),repmat(string(sid),height(rp),1),'Before',1,'NewVariableNames',{'Dataset','Subject'});
                B_writeComplete(rf,fullfile(sd,'REUSED_ARCHIVE_7_FOLDS.csv'));
                B_writeComplete(rp,fullfile(sd,'REUSED_ARCHIVE_7_PREDICTIONS.csv'));
                reused(end+1,:)={ds,sid,method,N,height(rf),height(rp)}; %#ok<AGROW>
                B_writeComplete(cell2table(reused,'VariableNames',{'Dataset','Subject','Method','Trials','Evaluations','Predictions'}),fullfile(out,'REUSED_ARCHIVE_7.csv'));
                fprintf('Reused 50 verified archived Common7 folds: %s %s\n',name,method);
                start=2;
            else
                start=1;
            end
            for mi=start:numel(montages)
                m=montages{mi};idx=indices{mi};nch=numel(idx);
                if strcmp(method,'MEMD')&&nch>16
                    availability(end+1,:)={ds,sid,m,nch,'MEMD','Unsupported: archived source accepts 3-16 channels'}; %#ok<AGROW>
                    B_writeComplete(cell2table(availability,'VariableNames',{'Dataset','Subject','Montage','NChannels','Method','Reason'}),fullfile(out,'UNAVAILABLE_METHODS.csv'));
                    continue;
                end
                [X,~,~]=B_commonPreprocess(raw(pairids,idx,:),y(pairids),fs,T(pairids,:),cfg);
                assert(size(X,2)==nch&&size(X,3)==300&&all(isfinite(X(:))),'Invalid paired EEG geometry');
                md=fullfile(sd,m);if ~isfolder(md),mkdir(md);end
                ck=fullfile(cacheRoot,name,m);if ~isfolder(ck),mkdir(ck);end
                if isfile(fullfile(md,'folds.csv'))
                    % Validate exact preprocessed inputs before accepting a completed montage.
                    for ii=1:numel(pairids)
                        cfile=fullfile(ck,sprintf('trial_%06d.mat',pairids(ii)));
                        assert(isfile(cfile),'Missing completed montage checkpoint: %s',cfile);
                        Z=load(cfile,'xin');
                        assert(isequaln(Z.xin,squeeze(X(ii,:,:))),'Completed montage input changed: %s',cfile);
                    end
                    [F,P,D,C]=R03_completed(md,A,y(pairids),pairids,cfg,method,nch);
                    fprintf('Completed montage verified; skipping decomposition and folds: %s %s %s\n',name,m,method);
                    V=table();
                else
                    [F,P,D,V,C]=R03_eval(X,y(pairids),pairids,A,cfg,methods,ds,sid,m,'Paired',false,F0,P0,D0,ck);
                    R03_write(md,F,P,D,V,C);
                end
                completed(end+1,:)={ds,sid,m,'Paired',nch,numel(pairids),height(F),height(V)}; %#ok<AGROW>
                R03_progress(out,completed);
                clear X F P D V C;
            end
            clear raw;

        end
    end
    assert(~isempty(completed),'No runs');
    if strcmpi(dataset,'all')
        if strcmp(method,'MVMD'),expectedNew=8450;else,expectedNew=5000;end
        assert(sum(cell2mat(completed(:,7)))==expectedNew&&sum(cell2mat(reused(:,5)))==4400,'Full new/reused count mismatch');
    end
    fprintf('\nR03 %s %s finished: %d fold-method evaluations (includes separate historical replay when needed); %d archive checks.\n',mode,stage,sum(cell2mat(completed(:,7))),sum(cell2mat(completed(:,8))));
    if isfile(fullfile(out,'FAILURE.txt'))
        [ok,msg]=movefile(fullfile(out,'FAILURE.txt'),fullfile(out,'RECOVERED_FAILURE.txt'),'f');
        assert(ok,'Cannot preserve prior failure log: %s',msg);
    end
    fid=fopen(fullfile(out,'SUCCESS.txt'),'w');assert(fid>=0,'Cannot write success marker');
    fprintf(fid,'All planned new paired montage-method runs completed; reused historical Common7 records are separate. Runtime results require scientific review.\n');fclose(fid);
catch ME
    fid=fopen(fullfile(out,'FAILURE.txt'),'w');fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));fclose(fid);
    fprintf(2,'Stopped: %s\nPartial results: %s\n',ME.message,out);rethrow(ME);
end
fprintf('Upload ZIP of: %s\n',out);
end

function S=R03_readSubjects(file)
% Explicit text import: do not allow readtable to infer mixed IDs as numbers.
assert(isfile(file),'Missing archived subject manifest: %s',file);
fid=fopen(file,'rt');assert(fid>=0,'Cannot open subject manifest: %s',file);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fgetl(fid);assert(ischar(header)&&strcmp(strtrim(header),'Dataset,Subject'),'Unexpected subject manifest header');
v=textscan(fid,'%s%s','Delimiter',',','Whitespace','', 'ReturnOnError',false);
assert(numel(v)==2&&numel(v{1})==numel(v{2}),'Invalid subject manifest columns');
d=strtrim(string(v{1}));id=strtrim(string(v{2}));
assert(all(strlength(d)>0)&all(strlength(id)>0),'Empty dataset or subject identifier');
S=table(d,id,'VariableNames',{'Dataset','Subject'});
end

function list=R03_ids(S,ds,mode,pilotIDs,names)
list=cellstr(string(S.Subject(string(S.Dataset)==ds)));
if strcmp(mode,'pilot'),wanted=pilotIDs{find(strcmp(names,ds),1)};assert(all(ismember(wanted,list)),'Pilot subject not archived');list=wanted;end
assert(~isempty(list),'No archived subjects');
end

function [montages,indices]=R03_montages(M,ds,labels)
q=M(string(M.Dataset)==ds,:);montages=cellstr(unique(string(q.Montage),'stable'));indices=cell(size(montages));
assert(~isempty(montages),'No montage definitions');
for j=1:numel(montages)
    t=sortrows(q(string(q.Montage)==montages{j},:),'Order');wanted=upper(string(t.Electrode));
    assert(isequal(t.Order(:),(1:height(t))')&&numel(unique(wanted))==numel(wanted),'Invalid montage specification');
    [tf,idx]=ismember(wanted,labels);assert(all(tf),'Electrode(s) missing for %s %s: %s',ds,montages{j},strjoin(cellstr(wanted(~tf)),', '));
    indices{j}=idx(:)';
end
assert(numel(indices{end})==numel(labels)&&numel(unique(indices{end}))==numel(labels),'Full montage differs from frozen sample-derived channel set: %s',ds);
end

function R03_checkFolds(A,y,ids,cfg,name)
for r=1:cfg.numRepeats
    aa=sortrows(A(A.Repeat==r,:),'TrialIndex');f=aa.Fold(ids);yy=y(ids);
    for k=1:cfg.numFolds
        assert(numel(unique(yy(f==k)))==2&&numel(unique(yy(f~=k)))==2,'Paired complete-case subset lacks class: %s repeat %d fold %d; review QC, do not regenerate splits',name,r,k);
    end
end
end

function [F,P,D,V,C]=R03_eval(X,y,ids,A,cfg,methods,ds,sid,montage,role,verify,F0,P0,D0,ck)
y=double(y(:));ids=double(ids(:));N=numel(y);nch=size(X,2);T=size(X,3);
assert(size(X,1)==N&&N==numel(ids),'Paired trial indexing mismatch');
frows=cell(0,22);prows=cell(0,12);drows=cell(0,22);vrows=cell(0,11);crows=cell(0,8);
% Trial-isolated decomposition once per trial; never fit to pooled train/test.
cache=struct();
for j=1:numel(methods)
    method=methods{j};if ~ismember(method,{'MEMD','MVMD'}),continue;end
    if strcmp(method,'MEMD'),assert(nch<=16,'Archived MEMD supports only <=16 channels');end
    modes=zeros(N,nch,T,2,'single');elapsed=zeros(N,1);nraw=zeros(N,1);
    fprintf('Trial-isolated %s: %s %s %s %d channels, %d trials\n',method,ds,sid,montage,nch,N);
    for i=1:N
        xin=squeeze(X(i,:,:));cacheFile=fullfile(ck,sprintf('trial_%06d.mat',ids(i)));
        if isfile(cacheFile)
            Z=load(cacheFile,'xin','qsave','n','elapsedTrial');
            assert(isequaln(Z.xin,xin),'Checkpoint input mismatch: %s',cacheFile);
            qsave=Z.qsave;n=Z.n;elapsedTrial=Z.elapsedTrial;
        else
            t=tic;
            if strcmp(method,'MEMD'),[q,n]=E_memsTrial(xin,cfg);else,[q,n]=E_mvmdTrial(xin,cfg);end
            assert(isequal(size(q),[nch T 2])&&all(isfinite(q(:))),'Invalid %s modes, archived trial %d',method,ids(i));
            qsave=single(q);elapsedTrial=toc(t);
            tmp=[cacheFile '.partial.mat'];save(tmp,'xin','qsave','n','elapsedTrial','-v7');
            [ok,msg]=movefile(tmp,cacheFile,'f');assert(ok,'Checkpoint write failed: %s',msg);
        end
        assert(isa(qsave,'single')&&isequal(size(qsave),[nch T 2])&&all(isfinite(qsave(:)))&& ...
            isscalar(n)&&isfinite(n)&&isscalar(elapsedTrial)&&isfinite(elapsedTrial)&&elapsedTrial>=0,'Invalid saved trial checkpoint');
        modes(i,:,:,:)=qsave;elapsed(i)=elapsedTrial;nraw(i)=n;
        crows(end+1,:)={ds,sid,montage,role,method,ids(i),elapsed(i),n}; %#ok<AGROW>
        if mod(i,20)==0||i==N,fprintf('  %s %d/%d trials (%.1f s cumulative)\n',method,i,N,sum(elapsed(1:i)));end
    end
    cache.(method)=struct('modes',modes,'elapsed',elapsed,'nraw',nraw);clear modes;
end
for r=1:cfg.numRepeats
    aa=sortrows(A(A.Repeat==r,:),'TrialIndex');fold=aa.Fold(ids);
    assert(isequal(aa.Label(ids),y),'Fold label alignment failure');
    for k=1:cfg.numFolds
        tr=find(fold~=k);te=find(fold==k);yt=y(tr);yy=y(te);
        assert(isempty(intersect(tr,te))&&numel(tr)+numel(te)==N&&numel(unique(yt))==2&&numel(unique(yy))==2,'Invalid split');
        Xtr=X(tr,:,:);Xte=X(te,:,:);
        for j=1:numel(methods)
            method=methods{j};total=tic;learnSec=NaN;trainDec=NaN;testDec=NaN;featureSec=NaN;
            ks=NaN;kt=NaN;fallback=NaN;controlFallback=NaN;source="NotApplicable";b=[];anchors=[];nDetected=NaN;nQuality=NaN;nSep=NaN;meanKappa=NaN;maxKappa=NaN;meanStability=NaN;maxStability=NaN;
            if ismember(method,{'CSP','FBCSP'})
                t=tic;
                if strcmp(method,'CSP'),bands=cfg.standardCSPBandHz;else,bands=cfg.fbcspBandsHz;end
                [Ft,Fe]=runBandCSP(Xtr,Xte,yt,cfg.fs,bands,cfg);featureSec=toc(t);
            elseif ismember(method,{'MEMD','MVMD'})
                ks=2;kt=2;source="TrialIsolatedFrequencySorted";
                % These are actual trial costs, shared across folds (do not sum over folds).
                trainDec=sum(cache.(method).elapsed(tr));testDec=sum(cache.(method).elapsed(te));
                t=tic;Mtr=double(cache.(method).modes(tr,:,:,:));Mte=double(cache.(method).modes(te,:,:,:));
                [Ft,Fe,~]=trainExtractModeCSP(Mtr,yt,Mte,struct('Ksignal',2),cfg);featureSec=toc(t);
            else
                local=cfg;t=tic;
                switch method
                    case {'AutoK','FixedK2_Adaptive'}
                        if strcmp(method,'FixedK2_Adaptive'),local.K_signal_range=2;end
                        model=learnTSGCEWDModel(Xtr,cfg.fs,local);ks=model.Ksignal;kt=model.Ktotal;b=model.boundariesHz;
                        fallback=double(model.fallbackUsed);source=string(model.boundarySource);anchors=model.peakAnchorsHz;
                        nDetected=model.numDetectedPeaks;nQuality=model.numAfterQuality;nSep=model.numAfterSeparation;
                        meanKappa=mean(model.rawKappa);maxKappa=max(model.rawKappa);meanStability=mean(model.rawStability);maxStability=max(model.rawStability);
                    case 'Fixed13'
                        ks=2;b=[0 13 cfg.residualCutoffHz cfg.fs/2];kt=3;source="Fixed13";
                    case 'PSD_K2'
                        ks=2;[b,controlFallback]=C_psdQuantileBoundaries(Xtr,cfg.fs,2,cfg);kt=3;source="PSD_K2";
                    case 'MEWT'
                        ks=2;[b,controlFallback,anchors]=E_mewtMeanSpectrumBoundaries(Xtr,cfg);kt=3;source="MEWT_MeanSpectrum_AdaptedK2";
                    otherwise,error('Unknown method %s',method);
                end
                learnSec=toc(t);
                assert(all(diff(b)>0)&&numel(b)==ks+2&&kt==ks+1,'Invalid boundaries');
                if ~strcmp(method,'AutoK'),assert(ks==2,'Expected two modes');end
                t=tic;Mtr=applyTSGCEWDFilterBank(Xtr,cfg.fs,b);trainDec=toc(t);
                t=tic;Mte=applyTSGCEWDFilterBank(Xte,cfg.fs,b);testDec=toc(t);
                t=tic;[Ft,Fe,~]=trainExtractModeCSP(Mtr,yt,Mte,struct('Ksignal',ks),local);featureSec=toc(t);
            end
            t=tic;[yh,sc,nRaw,nSel,note]=trainPredictLogisticTrainOnly(Ft,yt,Fe,cfg);classSec=toc(t);
            if strcmp(method,'CSP'),expected=4;elseif strcmp(method,'FBCSP'),expected=36;else,expected=4*ks;end
            assert(nRaw==expected&&numel(yh)==numel(te)&&all(ismember(yh,[1 2])),'Feature/prediction mismatch');
            ba=100*balancedAccuracy(yy,yh);acc=100*mean(yh(:)==yy(:));mf=100*B_macroF1(yy,yh);kap=cohenKappa(yy,yh);
            wall=toc(total); % iterative fold time excludes trial cache generation; see separate costs.
            if verify
                f=F0(string(F0.Method)==method&F0.Repeat==r&F0.Fold==k,:);
                p=sortrows(P0(string(P0.Method)==method&P0.Repeat==r&P0.Fold==k,:),'TrialIndex');
                assert(height(f)==1&&height(p)==numel(te)&&isequal(p.TrialIndex(:),ids(te))&&isequal(p.TrueLabel(:),yy),'Missing or misaligned historical baseline');
                bd=ba-f.BalancedAccuracyPercent;pm=nnz(p.PredictedLabel(:)~=yh(:));bdelta=NaN;km=true;fm=true;
                if ismember(method,{'AutoK','FixedK2_Adaptive'})
                    d=D0(string(D0.Method)==method&D0.Repeat==r&D0.Fold==k,:);assert(height(d)==1,'Missing TS diagnostic reference');
                    old=sscanf(strrep(strrep(char(d.BoundariesHz),'[',''),']',''),'%f')';
                    if numel(old)==numel(b),bdelta=max(abs(old-b));else,bdelta=Inf;end
                    km=ks==d.Ksignal&&kt==d.Ktotal;fm=fallback==d.Fallback;
                end
                pass=abs(bd)<1e-8&&pm==0&&km&&fm&&(isnan(bdelta)||bdelta<=0.005001);
                vrows(end+1,:)={ds,sid,method,r,k,bd,pm,bdelta,km,fm,pass}; %#ok<AGROW>
                assert(pass,'Historical baseline mismatch: %s %s %s repeat %d fold %d | BA delta %.12g | prediction mismatches %d | boundary delta %.12g',ds,sid,method,r,k,bd,pm,bdelta);
            end
            frows(end+1,:)={ds,sid,montage,role,nch,method,r,k,numel(tr),numel(te),acc,ba,mf,kap,ks,fallback,nRaw,nSel,learnSec,featureSec,classSec,wall}; %#ok<AGROW>
            drows(end+1,:)={ds,sid,montage,role,method,r,k,kt,source,R03_fullPrecisionVector(b),R03_fullPrecisionVector(anchors),controlFallback,nDetected,nQuality,nSep,string(note),trainDec,testDec,meanKappa,maxKappa,meanStability,maxStability}; %#ok<AGROW>
            for i=1:numel(te),prows(end+1,:)={ds,sid,montage,role,nch,method,r,k,ids(te(i)),yy(i),yh(i),double(sc(i))};end %#ok<AGROW>
            clear Ft Fe Mtr Mte;
        end
        fprintf('%s %s %s %s | repeat %d/%d fold %d/%d | %d methods\n',ds,sid,montage,role,r,cfg.numRepeats,k,cfg.numFolds,numel(methods));
    end
end
F=cell2table(frows,'VariableNames',{'Dataset','Subject','Montage','Role','NChannels','Method','Repeat','Fold','NTrain','NTest','AccuracyPercent','BalancedAccuracyPercent','MacroF1Percent','Kappa','Ksignal','Fallback','NfeaturesRaw','NfeaturesSelected','BoundaryLearningSeconds','FeatureSeconds','ClassifierSeconds','FoldWrapperSeconds'});
P=cell2table(prows,'VariableNames',{'Dataset','Subject','Montage','Role','NChannels','Method','Repeat','Fold','ArchivedTrialIndex','TrueLabel','PredictedLabel','Score'});
D=cell2table(drows,'VariableNames',{'Dataset','Subject','Montage','Role','Method','Repeat','Fold','Ktotal','BoundarySource','BoundariesHz','PeakAnchorsHz','ControlFallback','FineCandidateCount','AfterQualityCount','AfterSeparationCount','Note','TrainDecompositionSeconds','TestDecompositionSeconds','MeanRawConcentration','MaxRawConcentration','MeanRawTrialStability','MaxRawTrialStability'});
V=cell2table(vrows,'VariableNames',{'Dataset','Subject','Method','Repeat','Fold','BADelta','PredictionMismatches','MaxBoundaryDeltaHz','KMatch','FallbackMatch','Pass'});
C=cell2table(crows,'VariableNames',{'Dataset','Subject','Montage','Role','Method','ArchivedTrialIndex','TrialDecompositionSeconds','RawModeCount'});
assert(height(F)==cfg.numRepeats*cfg.numFolds*numel(methods),'Incomplete fold-method records');
assert(height(P)==cfg.numRepeats*N*numel(methods),'Incomplete held-out predictions');
assert(height(unique(F(:,{'Method','Repeat','Fold'})))==height(F),'Duplicate fold records');
assert(height(unique(P(:,{'Method','Repeat','Fold','ArchivedTrialIndex'})))==height(P),'Duplicate prediction records');
if verify,assert(height(V)==height(F)&&all(V.Pass),'Incomplete archive checks');end
end

function R03_write(md,F,P,D,V,C)
B_writeComplete(P,fullfile(md,'predictions.csv'));B_writeComplete(D,fullfile(md,'diagnostics.csv'));
if ~isempty(V),B_writeComplete(V,fullfile(md,'baseline_verification.csv'));end
if ~isempty(C),B_writeComplete(C,fullfile(md,'trial_decomposition_times.csv'));end
B_writeComplete(F,fullfile(md,'folds.csv')); % completion marker last
end

function [f,p]=R03_reuse7(F0,P0,A,y,method,cfg)
f=F0(string(F0.Method)==method,:);p=P0(string(P0.Method)==method,:);
assert(height(f)==cfg.numRepeats*cfg.numFolds&&height(p)==cfg.numRepeats*numel(y),'Archived 7-channel records incomplete');
R03_verifyFoldRecords(f,p,A,y,(1:numel(y))',cfg,method,'TrialIndex');
end

function [F,P,D,C]=R03_completed(md,A,y,ids,cfg,method,nch)
% folds.csv is written last and is the completion marker.
for file={'folds.csv','predictions.csv','diagnostics.csv','trial_decomposition_times.csv'}
    assert(isfile(fullfile(md,file{1})),'Incomplete completed-montage marker: %s',md);
end
F=readtable(fullfile(md,'folds.csv'),'TextType','string');
P=readtable(fullfile(md,'predictions.csv'),'TextType','string');
D=readtable(fullfile(md,'diagnostics.csv'),'TextType','string');
C=readtable(fullfile(md,'trial_decomposition_times.csv'),'TextType','string');
assert(height(F)==cfg.numRepeats*cfg.numFolds&&height(P)==cfg.numRepeats*numel(ids)&&height(D)==height(F)&&height(C)==numel(ids),'Incomplete checkpoint outputs');
assert(all(F.NChannels==nch)&&all(P.NChannels==nch)&&all(string(F.Role)=="Paired")&&all(string(P.Role)=="Paired")&&all(string(D.Role)=="Paired")&&all(string(C.Role)=="Paired"),'Incorrect completed montage');
assert(all(string(D.Method)==method)&&all(string(C.Method)==method)&&isequal(sort(C.ArchivedTrialIndex(:)),sort(ids(:)))&&all(isfinite(C.TrialDecompositionSeconds))&&all(C.TrialDecompositionSeconds>=0),'Invalid completed decomposition records');
assert(height(unique(D(:,{'Repeat','Fold'})))==height(D),'Duplicate diagnostic records');
R03_verifyFoldRecords(F,P,A,y,ids,cfg,method,'ArchivedTrialIndex');
end

function R03_verifyFoldRecords(F,P,A,y,ids,cfg,method,idColumn)
assert(all(string(F.Method)==method)&&all(string(P.Method)==method)&&all(ismember(P.PredictedLabel,[1 2])),'Invalid method or predictions');
for r=1:cfg.numRepeats
    aa=sortrows(A(A.Repeat==r,:),'TrialIndex');fold=aa.Fold(ids);
    assert(isequal(aa.Label(ids),y),'Archived label mismatch');
    for k=1:cfg.numFolds
        f=F(F.Repeat==r&F.Fold==k,:);p=sortrows(P(P.Repeat==r&P.Fold==k,:),idColumn);
        te=find(fold==k);
        assert(height(f)==1&&height(p)==numel(te)&&isequal(p.(idColumn),ids(te))&&isequal(p.TrueLabel,y(te)),'Archived trial/fold mismatch');
        ba=100*balancedAccuracy(p.TrueLabel,p.PredictedLabel);
        assert(abs(ba-f.BalancedAccuracyPercent)<1e-8,'Archived BA mismatch');
    end
end
end

function R03_progress(out,completed)
B_writeComplete(cell2table(completed,'VariableNames',{'Dataset','Subject','Montage','Role','NChannels','Trials','Evaluations','BaselineChecks'}),fullfile(out,'COMPLETED_MONTAGES.csv'));
end

function txt=R03_fullPrecisionVector(x)
if isempty(x),txt="[]";else,txt=string(['[' strtrim(sprintf('%.17g ',x)) ']']);end
end

function [X,y,fs,trialinfo,labels]=R03_load(cfg,ds,sid)
switch ds
    case 'IVa'
        file=fullfile(cfg.paths.IVa,['data_set_IVa_' sid '.mat']);assert(isfile(file),'Missing %s',file);
        S=load(file);assert(isfield(S,'cnt')&&isfield(S,'mrk')&&isfield(S,'nfo'),'Invalid IVa format');
        fs=double(S.nfo.fs);Xall=double(S.cnt)*0.1;
        labels=B_normalizeLabels(S.nfo.clab); ix=B_findCommon(labels,cfg.commonChannels,['IVa ' sid]);
        pos=double(S.mrk.pos(:));yy=double(S.mrk.y(:));
        assert(numel(pos)==numel(yy),'IVa marker count mismatch');
        valid=isfinite(yy);classes=sort(unique(yy(valid)));assert(numel(classes)==2,'Expected two IVa classes');
        inds=find(valid); nT=round(diff(cfg.epochSec)*fs); X=zeros(numel(inds),numel(labels),nT);good=false(numel(inds),1);
        for j=1:numel(inds)
            t=inds(j); first=pos(t)+round(cfg.epochSec(1)*fs);
            ii=first+(0:nT-1);
            if min(ii)<1 || max(ii)>size(Xall,1),continue;end
            Xi=Xall(ii,:)';
            if all(isfinite(Xi(ix,:)),'all'),X(j,:,:)=Xi;good(j)=true;end
        end
        X=X(good,:,:);yy=yy(inds(good));y=ones(numel(yy),1);y(yy==classes(2))=2;
        trialinfo=table(repmat(string(sid),numel(y),1),inds(good),string(yy),...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'Chinese'
        f=fullfile(cfg.paths.Chinese,[sid '_MI_left_right_clean.mat']);assert(isfile(f),'Missing %s',f);
        S=load(f);assert(all(isfield(S,{'X','y','fs','chanlabels'})),'Chinese V3 format mismatch');
        fs=double(S.fs(1)); labels=B_normalizeLabels(S.chanlabels);ix=B_findCommon(labels,cfg.commonChannels,['Chinese ' sid]);
        yy=double(S.y(:));xx=double(S.X); sz=size(xx);
        if sz(1)==numel(yy)&&sz(3)==numel(labels), xx=permute(xx,[1 3 2]);
        elseif sz(1)==numel(yy)&&sz(2)==numel(labels),xx=xx;
        elseif sz(3)==numel(yy)&&sz(1)==numel(labels),xx=permute(xx,[3 1 2]);
        elseif sz(2)==numel(yy)&&sz(1)==numel(labels),xx=permute(xx,[2 1 3]);
        else,error('Chinese X dimension labels/trials mismatch');end
        assert(isfield(S,'times_sec'),['Missing times_sec: cue-aligned time axis ' ...
            'must be verified rather than silently inferred']);
        t=double(S.times_sec(:));assert(numel(t)==size(xx,3),'Time axis mismatch');
        goodT=find(t>=cfg.epochSec(1)-1e-8 & t<cfg.epochSec(2)-1e-8);
        assert(numel(goodT)==round(diff(cfg.epochSec)*fs),'Chinese window duration mismatch');
        mask=ismember(yy,[1 2]);orig=find(mask);X=xx(mask,:,goodT);y=yy(mask);
        assert(all(isfinite(X(:,ix,:)),'all'),'Nonfinite common Chinese epochs');
        trialinfo=table(repmat(string(sid),numel(y),1),orig,y,...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'IV2a'
        lc=cfg;lc.dataDir=cfg.paths.IV2a;lc.labelDir=cfg.paths.IV2aLabels;lc.nEEG=22;lc.fsExpected=250;
        [Xt,yt,Xe,ye,testIDs,record,fs]=loadIV2aBinary(sid,lc);
        X=cat(1,Xt,Xe);labels=B_normalizeLabels(cfg.iv2aChannels);
        y=[yt;ye];
        trialinfo=table(repmat(string(sid),numel(y),1),...
            [repmat("T",numel(yt),1);repmat("E",numel(ye),1)],...
            [record.TrainOriginalIDs(:);testIDs(:)],y,...
            'VariableNames',{'Subject','Session','TrialID','OriginalLabel'});
    case 'Netherlands'
        lc=cfg;lc.dataDir=cfg.paths.Netherlands;lc.fsExpected=250;lc.nEEG=16;
        [runs,~]=loadNetherlandsSubject(str2double(sid),lc);
        [X,y,idx]=combineSelectedRuns(runs,0:3);
        labels=B_normalizeLabels(cfg.netherlandsChannels);fs=250;
        trialinfo=table(repmat(string(sid),numel(y),1),idx.Run,idx.OriginalTrial,idx.GlobalTrial,y,...
            'VariableNames',{'Subject','Run','OriginalTrial','GlobalTrial','OriginalLabel'});
    otherwise,error('Unsupported dataset');
end
assert(size(X,1)==numel(y),'EEG label count mismatch');
assert(size(X,2)==numel(labels),'Full channel-label mismatch');
assert(numel(unique(y))==2 && all(ismember(y,[1 2])),'Binary labels must be 1,2');
end

function [X,y,T]=B_commonPreprocess(X,y,fs,T,cfg)
% Fixed resampling of EACH EPOCH (not the continuous EEG); anti-alias FIR in resample.
assert(fs>=cfg.fs,'No upsampling required/expected.');
[p,q]=rat(cfg.fs/fs,1e-10);
n=size(X,1);ch=size(X,2);tgt=round(diff(cfg.epochSec)*cfg.fs);
Xnew=zeros(n,ch,tgt);
for i=1:n
    Xi=squeeze(X(i,:,:))';
    if p~=q,Yi=resample(Xi,p,q);else,Yi=Xi;end
    assert(size(Yi,1)==tgt,'Resample length mismatch: expected %d got %d',tgt,size(Yi,1));
    assert(all(isfinite(Yi(:))),'Nonfinite EEG after resampling');
    Xnew(i,:,:)=Yi';
end
X=bandpassEpochs(Xnew,cfg.fs,cfg.bandHz);
X=X-mean(X,3);
assert(all(isfinite(X(:))),'Bad preprocessing data');
y=double(y(:));assert(height(T)==numel(y),'Trial metadata mismatch');
end

function f=B_macroF1(y,yhat)
f=zeros(2,1);
for ii=1:2
    tp=sum(y==ii & yhat==ii);fp=sum(y~=ii & yhat==ii);fn=sum(y==ii & yhat~=ii);
    den=2*tp+fp+fn;f(ii)=0;
    if den>0,f(ii)=2*tp/den;end
end
f=mean(f);
end

function B_writeComplete(T,file)
% Write to a temporary file then move to avoid misidentifying partial results.
tmp=[file '.partial'];writetable(T,tmp,'FileType','text','Delimiter',',');
[ok,msg]=movefile(tmp,file,'f');assert(ok,'Cannot commit CSV: %s',msg);
end
function labels=B_normalizeLabels(raw)
if iscell(raw),labels=string(raw(:));
elseif isstring(raw),labels=raw(:);
elseif ischar(raw),labels=string(cellstr(raw));
else,error('Unrecognised channel labels');end
labels=upper(strtrim(labels));
end
function idx=B_findCommon(raw,wanted,where)
idx=zeros(1,numel(wanted));
for i=1:numel(wanted)
    h=find(strcmpi(raw,wanted{i}));assert(numel(h)==1,'Expected unique electrode %s in %s',wanted{i},where);idx(i)=h;
end
fprintf('%s verified common EEG montage: %s\n',where,strjoin(wanted,', '));
end

% BEGIN provenance-preserved source loaders with explicit harmonised QC edits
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

function [X,y,trialInfo]=combineSelectedRuns(runs,runIDs)
    assert(~isempty(runIDs),'Empty run-ID list.');
    assert(all(ismember(runIDs,0:3)),'Invalid run-ID.');
    X=[]; y=[]; run=[]; originalTrial=[]; globalTrial=[];
    for k=runIDs
        rr=runs(k+1);
        assert(rr.Run==k,'Run structure mismatch.');
        X=cat(1,X,rr.X);
        y=[y;rr.y]; %#ok<AGROW>
        n=numel(rr.y);
        run=[run;repmat(k,n,1)]; %#ok<AGROW>
        originalTrial=[originalTrial;rr.OriginalTrial]; %#ok<AGROW>
        globalTrial=[globalTrial;rr.GlobalTrial]; %#ok<AGROW>
    end
    assert(numel(y)==size(X,1),'Trial label alignment failure.');
    trialInfo=struct('Run',run,'OriginalTrial',originalTrial,...
        'GlobalTrial',globalTrial);
end


% BEGIN shared corrected V3 engine from original executed IV2a pipeline
function [Ftrain,Ftest] = runBandCSP(Xtrain,Xtest,ytrain,fs,bands,cfg)
    Ftrain=[];Ftest=[];
    for bi=1:size(bands,1)
        Xt=bandpassEpochs(Xtrain,fs,bands(bi,:));
        Xe=bandpassEpochs(Xtest,fs,bands(bi,:));
        mdl=trainCSP(Xt,ytrain,cfg.cspPairs,cfg.cspReg);
        Ft=extractCSPFeatures(Xt,mdl.W);
        Fe=extractCSPFeatures(Xe,mdl.W);
        Ftrain=[Ftrain Ft]; %#ok<AGROW>
        Ftest=[Ftest Fe]; %#ok<AGROW>
    end
end

function T=makeOutputTable(rows,names)
    if isempty(rows)
        T=cell2table(cell(0,numel(names)),'VariableNames',names);
    else
        T=cell2table(rows,'VariableNames',names);
    end
end

function writeOneCSV(rows,names,pathName)
    if isempty(rows)
        fid=fopen(pathName,'w');
        assert(fid~=-1,'Cannot open output: %s',pathName);
        fprintf(fid,'%s\n',strjoin(names,','));
        fclose(fid);
    else
        T=makeOutputTable(rows,names);
        writetable(T,pathName);
    end
end


function [yhat,score,nRaw,nSel,note] = trainPredictLogisticTrainOnly(FtrRaw,ytr,FteRaw,cfg)
    nRaw=size(FtrRaw,2); note='';
    % Strict TRAIN-ONLY determination; do not examine held-out data to retain columns.
    good=all(isfinite(FtrRaw),1) & std(FtrRaw,0,1)>1e-10;
    Ftr=FtrRaw(:,good); Fte=FteRaw(:,good);
    if isempty(Ftr), error('No finite, variable training features.'); end
    [Ftr,mu,sigma]=zscoreTrain(Ftr);
    % Test-set missing values receive the TRAINING mean (z-score zero).
    badTest=~isfinite(Fte);
    if any(badTest(:))
        trainMeans=repmat(mu,size(Fte,1),1);
        Fte(badTest)=trainMeans(badTest);
        note='Nonfinite test values imputed with training means';
    end
    Fte=zscoreApply(Fte,mu,sigma);
    if cfg.useFeatureSelection
        idx=rankFeaturesTstat(Ftr,ytr,cfg.maxSelectedFeatures);
        Ftr=Ftr(:,idx); Fte=Fte(:,idx);
    end
    nSel=size(Ftr,2);
    M=fitclinear(Ftr,ytr(:),'Learner','logistic','Regularization','ridge', ...
        'ClassNames',[1;2], 'Lambda',cfg.ridgeLambda);
    [yhat,rawScore]=predict(M,Fte);
    yhat=double(yhat(:));
    score=extractPositiveClassScore(rawScore,yhat);
end

function Xout = bandpassEpochs(X, fs, bandHz)
    % X: trials x channels x time. Filtering uses fixed, pre-specified bands;
    % no label/test information is learned here.
    Xout = zeros(size(X));
    Wn = bandHz ./ (fs/2);
    Wn(1) = max(Wn(1), 0.001);
    Wn(2) = min(Wn(2), 0.999);
    if Wn(2) <= Wn(1)
        error('Invalid bandpass band: %.2f-%.2f Hz', bandHz(1), bandHz(2));
    end
    [b,a] = butter(4, Wn, 'bandpass');
    for i = 1:size(X,1)
        Xi = squeeze(X(i,:,:))';      % time x channels
        Yi = filtfilt(b,a,double(Xi));
        Xout(i,:,:) = Yi';
    end
end

function model = learnTSGCEWDModel(X, fs, cfg)
    % X: trials x channels x time
    % This function uses the corrected synthetic-stage CS-PMD automatic-K logic.
    % It does not use labels, validation trials, true K, or true boundaries.
    [nTrial, nChan, nT] = size(X);
    nfft = max(512, 2^nextpow2(nT));
    fFull = (0:(nfft/2)) * fs / nfft;
    bandMask = fFull >= cfg.evidenceBandHz(1) & fFull <= cfg.evidenceBandHz(2);
    f = fFull(bandMask);
    nF = numel(f);

    Psum = zeros(1, nF);
    trialMeanP = zeros(nTrial, nF);
    Fcoef = complex(zeros(nTrial, nChan, nF));

    for r = 1:nTrial
        Xi = squeeze(X(r,:,:));              % channels x time
        Fi = fft(Xi, nfft, 2);
        Fi = Fi(:, 1:(nfft/2+1));
        FiBand = Fi(:, bandMask);
        Pi = abs(FiBand).^2;
        PiNorm = Pi ./ (sum(Pi, 2) + eps);
        Psum = Psum + sum(PiNorm, 1);
        trialMeanP(r,:) = mean(PiNorm, 1);
        Fcoef(r,:,:) = FiBand;
    end

    Pbar = Psum ./ (nTrial * nChan + eps);

    kappa = zeros(1, nF);
    for fi = 1:nF
        A = squeeze(Fcoef(:,:,fi));           % trials x channels
        S = (A' * A) ./ max(nTrial, 1);       % Hermitian cross-spectral matrix
        trS = real(trace(S));
        if trS <= eps
            kappa(fi) = 0;
        else
            ev = eig((S + S')/2);
            kappa(fi) = max(real(ev)) / (trS + eps);
        end
    end

    stab = zeros(1, nF);
    for fi = 1:nF
        mu = mean(trialMeanP(:,fi));
        sd = std(trialMeanP(:,fi));
        stab(fi) = 1 / (1 + sd/(mu + eps));
    end

    Pn = normalize01(smoothVector(Pbar, cfg.consensusSmoothBins));
    Kn = normalize01(smoothVector(kappa, cfg.consensusSmoothBins));
    Sn = normalize01(smoothVector(stab, cfg.consensusSmoothBins));

    % R02 optional ablation: remove a curve at every subsequent stage.
    % This branch is absent in the frozen baseline configuration.
    if isfield(cfg,'R02_omit')
        omit=logical(cfg.R02_omit);
        assert(numel(omit)==3 && ~all(omit),'Invalid ablation flags');
        if omit(1), Pn(:)=0;cfg.alphaPower=0;end
        if omit(2), Kn(:)=0;cfg.betaCoherence=0;end
        if omit(3), Sn(:)=0;cfg.gammaStability=0;end
    end

    Q = (Pn .^ cfg.alphaPower) .* ((cfg.consensusFloor + Kn) .^ cfg.betaCoherence) .* ...
        ((cfg.consensusFloor + Sn) .^ cfg.gammaStability);
    Q = normalize01(smoothVector(Q, cfg.consensusSmoothBins));

    [peakAnchors, Ksignal, sel] = estimateKandPeaks_CSPMD(f, Q, Pn, Kn, Sn, cfg);
    peakAnchors = sort(peakAnchors(:)');

    internalBoundaries = zeros(1, max(Ksignal-1,0));
    for i = 1:(Ksignal-1)
        internalBoundaries(i) = svmbBoundary(f, Q, Pn, Kn, Sn, peakAnchors(i), peakAnchors(i+1), cfg);
    end

    boundariesHz = [0, internalBoundaries, cfg.residualCutoffHz, fs/2];
    boundariesHz = enforceIncreasingBoundaries(boundariesHz, fs);

    model = struct();
    model.fEvidence = f;
    model.Pn = Pn;
    model.Kn = Kn;
    model.Sn = Sn;
    model.Q = Q;
    model.peakAnchorsHz = peakAnchors;
    model.peakScores = sel.peakQuality;
    model.boundariesHz = boundariesHz;
    model.Ksignal = Ksignal;                  % signal K from CS-PMD peak anchors
    model.Ktotal = numel(boundariesHz) - 1;    % includes residual filter
    model.residualModes = model.Ktotal - model.Ksignal;
    model.modeDiscovery = sel.modeDiscovery;
    model.boundarySource = "SVMB-" + sel.boundarySource;
    model.fallbackUsed = sel.fallbackUsed;
    model.KSelectionScore = sel.KSelectionScore;
    % Diagnostics only: no modification to spectral learning.
    model.numDetectedPeaks=sel.numDetectedPeaks;
    model.numAfterQuality=sel.numAfterQuality;
    model.numAfterSeparation=sel.numAfterSeparation;
    model.rawKappa=kappa;
    model.rawStability=stab;

end

function [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(f,q,p,c,s,cfg)
    % Coherence-Stability Persistent Mode Discovery (CS-PMD), adapted from
    % the corrected synthetic validation code. No true K or true boundary is used.
    q = normalize01(q(:).');
    p = normalize01(p(:).');
    c = normalize01(c(:).');
    s = normalize01(s(:).');
    f = f(:).';

    minK = min(cfg.K_signal_range);
    maxK = max(cfg.K_signal_range);
    df = mean(diff(f));

    support = normalize01(0.50*q + 0.18*p + 0.18*c + 0.14*s);
    csGate = 0.35 + 0.35*c + 0.30*s;
    robustSupport = normalize01(support .* csGate);

    scaleWins = unique(max(3, round(cfg.consensusSmoothBins .* cfg.persistenceScales)));
    for ii = 1:numel(scaleWins)
        if mod(scaleWins(ii),2)==0, scaleWins(ii)=scaleWins(ii)+1; end
    end
    scaleCurves = zeros(numel(scaleWins),numel(f));
    for ii = 1:numel(scaleWins)
        scaleCurves(ii,:) = normalize01(smoothVector(robustSupport,scaleWins(ii)));
    end

    fine = scaleCurves(1,:);
    ispk = false(size(fine));
    ispk(2:end-1) = fine(2:end-1)>fine(1:end-2) & fine(2:end-1)>=fine(3:end);
    loc = find(ispk);

    if ~isempty(loc)
        localProm = zeros(size(loc));
        for ii = 1:numel(loc)
            j = loc(ii);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            localProm(ii) = fine(j) - min(fine(L:R));
        end
        minAbs = max(cfg.peakAbsThreshold, cfg.peakRelativeThreshold*max(fine));
        keep = fine(loc)>=minAbs & localProm>=cfg.peakLocalPromFrac;
        loc = loc(keep);
    end

    numDetected = numel(loc);
    numAfterQuality=NaN;numAfterSeparation=NaN;
    fallbackUsed = false;
    source = "CS-PMD-persistent";

    if isempty(loc)
        fallbackUsed = true;
        source = "CS-PMD-weighted-cluster-fallback";
        Ksig = minK;
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    else
        candF = f(loc);
        candFine = fine(loc);
        candP = interp1(f,p,candF,'linear','extrap');
        candC = interp1(f,c,candF,'linear','extrap');
        candS = interp1(f,s,candF,'linear','extrap');

        candPersistence = zeros(size(candF));
        for jj = 1:numel(candF)
            hits = 0;
            vals = zeros(1,numel(scaleWins));
            for sc = 1:numel(scaleWins)
                yc = scaleCurves(sc,:);
                pk = false(size(yc));
                pk(2:end-1) = yc(2:end-1)>yc(1:end-2) & yc(2:end-1)>=yc(3:end);
                near = find(pk & abs(f-candF(jj))<=cfg.persistenceMatchHz);
                if ~isempty(near)
                    hits = hits + 1;
                    vals(sc) = max(yc(near));
                else
                    [~,nearest] = min(abs(f-candF(jj)));
                    vals(sc) = yc(nearest);
                end
            end
            candPersistence(jj) = 0.60*(hits/numel(scaleWins)) + 0.40*mean(vals);
        end

        candProm = zeros(size(candF));
        for jj = 1:numel(candF)
            j = loc(jj);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            candProm(jj) = fine(j) - min(fine(L:R));
        end
        candProm = normalize01(candProm);

        peakQuality = candFine .* ...
            (0.35 + 0.25*candC + 0.25*candS + 0.15*candP) .* ...
            (0.50 + 0.50*candPersistence) .* ...
            (0.50 + 0.50*candProm);
        peakQuality = normalize01(peakQuality);

        qualityFloor = max(cfg.peakQualityMinFrac, 0.20*max(peakQuality));
        keep = candPersistence >= cfg.persistenceMin & peakQuality >= qualityFloor;
        if sum(keep) < minK
            keep = peakQuality >= qualityFloor;
        end

        numAfterQuality=sum(keep);
        candF = candF(keep);
        peakQuality = peakQuality(keep);

        if numel(candF) < minK
            fallbackUsed = true;
            source = "CS-PMD-coverage-repair";
            Ksig = minK;
            peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
            peakQuality = ones(size(peaks));
        else
            [~,ord] = sort(peakQuality,'descend');
            candF = candF(ord); peakQuality = peakQuality(ord);
            selected = [];
            selectedQ = [];
            for jj = 1:numel(candF)
                if isempty(selected) || all(abs(candF(jj)-selected)>=cfg.peakMinDistanceHz)
                    selected(end+1) = candF(jj); %#ok<AGROW>
                    selectedQ(end+1) = peakQuality(jj); %#ok<AGROW>
                end
                if numel(selected) >= maxK, break; end
            end
            selected = selected(:).'; selectedQ = selectedQ(:).';
            numAfterSeparation=numel(selected);

            if numel(selected) < minK
                fallbackUsed = true;
                source = "CS-PMD-cluster-repair";
                Ksig = minK;
                peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
                peakQuality = ones(size(peaks));
            else
                maxCandK = min(numel(selected),maxK);
                totalQ = sum(selectedQ(1:maxCandK)) + eps;
                cumQ = cumsum(selectedQ(1:maxCandK)) / totalQ;
                Kcoverage = find(cumQ >= cfg.peakEnergyCoverage, 1, 'first');
                if isempty(Kcoverage), Kcoverage = maxCandK; end
                Kcoverage = max(minK,min(Kcoverage,maxCandK));

                bestScore = -inf;
                bestK = Kcoverage;
                for K = minK:maxCandK
                    pk = sort(selected(1:K));
                    qk = selectedQ(1:K);
                    sepPenalty = 0;
                    if K>1
                        sepPenalty = sum(max(0,cfg.mergeMinModeWidthHz-diff(pk))) / cfg.mergeMinModeWidthHz;
                    end
                    coverageGain = sum(qk)/totalQ;
                    score = coverageGain - cfg.modelPenalty*K - 0.08*sepPenalty;
                    if K == Kcoverage
                        score = score + 0.04;
                    end
                    if score > bestScore
                        bestScore = score;
                        bestK = K;
                    end
                end

                Ksig = bestK;
                % CRITICAL: quality and anchor must retain their pairing after sort.
                [peaks, peakSortOrder] = sort(selected(1:Ksig));
                peakQuality = selectedQ(peakSortOrder);
            end
        end
    end

    if numel(peaks) > minK
        [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,robustSupport,peaks,peakQuality,cfg,minK);
    end

    Ksig = numel(peaks);
    if numel(unique(round(peaks,3))) < Ksig
        fallbackUsed = true;
        source = "CS-PMD-quantile-repair";
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    end

    sel = struct();
    sel.K_signal = Ksig;
    sel.fallbackUsed = fallbackUsed;
    sel.numDetectedPeaks = numDetected;
    sel.numAfterQuality=numAfterQuality;
    sel.numAfterSeparation=numAfterSeparation;
    sel.peaksHz = peaks;
    sel.peakQuality = peakQuality;
    sel.boundarySource = source;
    sel.modeDiscovery = "CS-PMD-autoK-synthetic-matched";
    sel.KSelectionScore = sum(interp1(f,robustSupport,peaks,'linear','extrap')) - cfg.modelPenalty*Ksig;
end

function [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,support,peaks,peakQuality,cfg,minK)
    [peaks, peakSortOrder] = sort(peaks(:).');
    peakQuality = peakQuality(:).';
    if numel(peakQuality) ~= numel(peaks)
        peakQuality = interp1(f,support,peaks,'linear','extrap');
    else
        peakQuality = peakQuality(peakSortOrder);
    end

    changed = true;
    while changed && numel(peaks) > minK
        changed = false;
        K = numel(peaks);
        removeIdx = [];

        for i = 2:K-1
            neigh = max(peakQuality([i-1 i+1]));
            if peakQuality(i) < cfg.mergeWeakPeakRatio * neigh
                removeIdx = i;
                break;
            end
        end

        if isempty(removeIdx)
            d = diff(peaks);
            [minD,di] = min(d);
            if minD < cfg.mergeMinModeWidthHz
                if peakQuality(di) <= peakQuality(di+1)
                    removeIdx = di;
                else
                    removeIdx = di+1;
                end
            end
        end

        if isempty(removeIdx)
            for i = 1:K-1
                idx = f>=peaks(i) & f<=peaks(i+1);
                if any(idx)
                    valley = min(support(idx));
                    pkMin = min(peakQuality(i),peakQuality(i+1));
                    depth = pkMin - valley;
                    if depth < cfg.mergeShallowValleyFrac * max(peakQuality)
                        if peakQuality(i) <= peakQuality(i+1)
                            removeIdx = i;
                        else
                            removeIdx = i+1;
                        end
                        break;
                    end
                end
            end
        end

        if ~isempty(removeIdx) && numel(peaks)-1 >= minK
            peaks(removeIdx) = [];
            peakQuality(removeIdx) = [];
            changed = true;
        end
    end
end

function peaks = evidenceClusterPeaks(f,score,K)
    f = f(:); score = normalize01(score(:));
    w = score.^2; w(score<0.05) = 0;
    if sum(w)<=eps
        peaks = linspace(min(f)+1,max(f)-1,K);
        return;
    end
    w = w/sum(w);
    centres = weightedQuantile(f,w,linspace(0.15,0.85,K));
    centres = centres(:)';
    for iter = 1:60
        D = abs(f-centres);
        [~,lab] = min(D,[],2);
        newC = centres;
        for k = 1:K
            id = lab==k;
            if sum(w(id))>eps
                newC(k) = sum(f(id).*w(id))/sum(w(id));
            end
        end
        newC = sort(newC);
        if max(abs(newC-centres))<1e-4, break; end
        centres = newC;
    end
    D = abs(f-centres); [~,lab] = min(D,[],2);
    peaks = zeros(1,K);
    for k = 1:K
        id = lab==k;
        if ~any(id)
            peaks(k) = centres(k);
        else
            ff = f(id); ss = score(id); [~,mx] = max(ss); peaks(k) = ff(mx);
        end
    end
    peaks = sort(peaks);
end

function q = weightedQuantile(x,w,probs)
    [x,ord] = sort(x(:)); w = w(ord); cw = cumsum(w)/sum(w); q = zeros(size(probs));
    for i = 1:numel(probs)
        idx = find(cw>=probs(i),1,'first');
        if isempty(idx), q(i) = x(end); else, q(i) = x(idx); end
    end
end

function bhz = svmbBoundary(f,curve,pbar,kappa,stab,lp,rp,cfg)
    f = f(:).'; curve = curve(:).'; pbar = pbar(:).'; kappa = kappa(:).'; stab = stab(:).';
    L = lp + cfg.valleyGuardHz; R = rp - cfg.valleyGuardHz;
    if R<=L, bhz = (lp+rp)/2; return; end
    idx = f>=L & f<=R;
    if ~any(idx), bhz = (lp+rp)/2; return; end
    ff = f(idx);
    V = 0.55*normalize01(curve(idx)) + 0.20*normalize01(pbar(idx)) + ...
        0.15*normalize01(kappa(idx)) + 0.10*normalize01(stab(idx));
    V = normalize01(V);
    thr = min(V) + cfg.valleyQuantile*(max(V)-min(V)+eps);
    low = V<=thr;
    if ~any(low)
        [~,ord] = sort(V,'ascend'); low = false(size(V));
        low(ord(1:max(3,round(cfg.lowValleyFallbackFrac*numel(ord))))) = true;
    end
    fLow = ff(low); vLow = V(low);
    mid = (lp+rp)/2; span = max(rp-lp,eps);
    mass = (max(vLow)-vLow+eps).*exp(-cfg.centerBiasStrength*((fLow-mid)./(0.5*span)).^2) ./ ...
           (1+cfg.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));
    if sum(mass)<=eps, bhz = median(fLow); else, bhz = sum(fLow.*mass)/sum(mass); end
    bhz = max(L,min(R,bhz));
end

function b = enforceIncreasingBoundaries(b, fs)
    b = b(:)';
    b(1) = 0;
    b(end) = fs/2;
    for i = 2:numel(b)
        if b(i) <= b(i-1) + 0.25
            b(i) = b(i-1) + 0.25;
        end
    end
    if b(end-1) >= fs/2
        b(end-1) = fs/2 - 0.25;
    end
end

function modes = applyTSGCEWDFilterBank(X, fs, boundariesHz)
    % Smooth tight-frame-like empirical-wavelet filter bank.
    % X: trials x channels x time
    [nTrial, nChan, nT] = size(X);
    K = numel(boundariesHz) - 1;
    modes = zeros(nTrial, nChan, nT, K);

    f = (0:nT-1) * fs / nT;
    fSym = min(f, fs - f);
    tau = 1.50;
    H = buildTightFilters(fSym, boundariesHz, fs, tau);

    for k = 1:K
        mask = H(k,:);
        for r = 1:nTrial
            Xi = squeeze(X(r,:,:));
            Yi = real(ifft(fft(Xi, [], 2) .* mask, [], 2));
            modes(r,:,:,k) = Yi;
        end
    end
end

function H = buildTightFilters(freqFold,b,fs,tau)
    K = numel(b)-1; N = numel(freqFold); U = zeros(K,N);
    for k = 1:K
        if k==1, L = ones(1,N); else, L = smoothRise(freqFold,b(k),tau); end
        if k==K, Rw = ones(1,N); else, Rw = smoothFall(freqFold,b(k+1),tau); end
        U(k,:) = L.*Rw;
    end
    H = U ./ sqrt(sum(U.^2,1)+eps);
    H(:,freqFold<0 | freqFold>fs/2) = 0;
end

function y = smoothRise(f,c,tau)
    y = zeros(size(f)); y(f>=c+tau)=1;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5-0.5*cos(pi*u);
end

function y = smoothFall(f,c,tau)
    y = ones(size(f)); y(f>=c+tau)=0;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5+0.5*cos(pi*u);
end

function [Ftr, Fte, names] = trainExtractModeCSP(modesTr, ytr, modesTe, model, cfg)
    Ksig = model.Ksignal;
    Ftr = [];
    Fte = [];
    names = {};
    for k = 1:Ksig
        XkTr = squeeze(modesTr(:,:,:,k));
        XkTe = squeeze(modesTe(:,:,:,k));
        csp = trainCSP(XkTr, ytr, cfg.cspPairs, cfg.cspReg);
        Ft1 = extractCSPFeatures(XkTr, csp.W);
        Ft2 = extractCSPFeatures(XkTe, csp.W);
        Ftr = [Ftr, Ft1]; %#ok<AGROW>
        Fte = [Fte, Ft2]; %#ok<AGROW>
        for j = 1:size(Ft1,2)
            names{end+1} = sprintf('D_Mode%d_CSP%d_LogVar', k, j); %#ok<AGROW>
        end
    end
end

function csp = trainCSP(X, y, pairs, reg)
    % X: trials x channels x time
    classes = unique(y(:));
    if numel(classes) ~= 2
        error('CSP requires exactly two classes.');
    end
    C1 = meanCovariance(X(y==classes(1),:,:));
    C2 = meanCovariance(X(y==classes(2),:,:));
    nC = size(C1,1);
    C1 = (1-reg)*C1 + reg*eye(nC)/nC;
    C2 = (1-reg)*C2 + reg*eye(nC)/nC;
    Csum = C1 + C2 + reg*eye(nC)/nC;
    [V,D] = eig(C1, Csum);
    [~, order] = sort(diag(D), 'descend');
    V = real(V(:,order));
    pairs = min(pairs, floor(nC/2));
    W = [V(:,1:pairs), V(:,end-pairs+1:end)];
    csp = struct('W', W, 'classes', classes);
end

function C = meanCovariance(X)
    nTrial = size(X,1);
    nChan = size(X,2);
    C = zeros(nChan,nChan);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Ci = Xi * Xi';
        Ci = Ci ./ (trace(Ci) + eps);
        C = C + Ci;
    end
    C = C ./ max(nTrial,1);
end

function F = extractCSPFeatures(X, W)
    nTrial = size(X,1);
    nFeat = size(W,2);
    F = zeros(nTrial, nFeat);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Z = W' * Xi;
        v = var(Z,0,2);
        F(i,:) = log((v ./ (sum(v) + eps)) + eps)';
    end
end

function [Z, mu, sigma] = zscoreTrain(X)
    mu = mean(X, 1);
    sigma = std(X, 0, 1);
    sigma(sigma < 1e-10) = 1;
    Z = (X - mu) ./ sigma;
end

function Z = zscoreApply(X, mu, sigma)
    Z = (X - mu) ./ sigma;
end

function idx = rankFeaturesTstat(X, y, maxFeatures)
    y = y(:);
    cls = unique(y);
    if numel(cls) ~= 2
        idx = 1:min(size(X,2), maxFeatures);
        return;
    end
    X1 = X(y==cls(1),:);
    X2 = X(y==cls(2),:);
    m1 = mean(X1,1); m2 = mean(X2,1);
    v1 = var(X1,0,1); v2 = var(X2,0,1);
    n1 = size(X1,1); n2 = size(X2,1);
    score = abs(m1 - m2) ./ sqrt(v1./max(n1,1) + v2./max(n2,1) + eps);
    [~, order] = sort(score, 'descend');
    cap = min([maxFeatures, size(X,2), max(1, floor(size(X,1)/2))]);
    idx = order(1:cap);
end

function s = extractPositiveClassScore(score, yhat)
    if isempty(score)
        s = double(yhat == 2);
    elseif size(score,2) >= 2
        s = score(:,end);
    else
        s = score(:);
    end
    s = double(s(:));
end

function met = computeMetrics(ytrue, yhat, score)
    ytrue = double(ytrue(:));
    yhat = double(yhat(:));
    met = struct();
    met.Accuracy = mean(ytrue == yhat);
    met.BalancedAccuracy = balancedAccuracy(ytrue, yhat);
    met.Kappa = cohenKappa(ytrue, yhat);
    met.AUC = binaryAUC(ytrue, score, 2);
end

function b = balancedAccuracy(y, yh)
    classes = unique(y(:));
    rec = nan(numel(classes),1);
    for i = 1:numel(classes)
        mask = y == classes(i);
        rec(i) = mean(yh(mask) == classes(i));
    end
    b = mean(rec, 'omitnan');
end

function k = cohenKappa(y, yh)
    classes = unique([y(:); yh(:)]);
    C = zeros(numel(classes));
    for i = 1:numel(classes)
        for j = 1:numel(classes)
            C(i,j) = sum(y == classes(i) & yh == classes(j));
        end
    end
    n = sum(C(:));
    if n == 0, k = NaN; return; end
    po = trace(C) / n;
    pe = sum(sum(C,2) .* sum(C,1)') / (n^2);
    k = (po - pe) / (1 - pe + eps);
end

function auc = binaryAUC(y, score, posClass)
    y = y(:);
    score = score(:);
    ok = isfinite(score);
    y = y(ok); score = score(ok);
    pos = y == posClass;
    nPos = sum(pos); nNeg = sum(~pos);
    if nPos == 0 || nNeg == 0
        auc = NaN;
        return;
    end
    ranks = tiedRankLocal(score);
    auc = (sum(ranks(pos)) - nPos*(nPos+1)/2) / (nPos*nNeg);
end

function r = tiedRankLocal(x)
    [xs, order] = sort(x(:));
    r = zeros(size(x(:)));
    i = 1;
    while i <= numel(xs)
        j = i;
        while j < numel(xs) && xs(j+1) == xs(i)
            j = j + 1;
        end
        r(order(i:j)) = (i + j)/2;
        i = j + 1;
    end
end

function y = smoothVector(x, win)
    % Robust moving-average smoother used by CS-PMD evidence curves.
    % This local function is included so the script is fully self-contained.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    if nargin < 2 || isempty(win) || ~isfinite(win)
        y = x;
    else
        win = max(1, round(win));
        if win <= 1 || numel(x) <= 2
            y = x;
        else
            if mod(win, 2) == 0
                win = win + 1;
            end
            win = min(win, numel(x));
            if mod(win, 2) == 0
                win = max(1, win - 1);
            end
            if exist('smoothdata', 'file') == 2
                y = smoothdata(x, 'movmean', win);
            else
                pad = floor(win/2);
                xp = [repmat(x(1), 1, pad), x, repmat(x(end), 1, pad)];
                kernel = ones(1, win) / win;
                y = conv(xp, kernel, 'valid');
            end
        end
    end
    if wasColumn
        y = y(:);
    end
end

function y = normalize01(x)
    % Robust min-max normalization to [0, 1].
    % Keeps NaNs out of the scaling calculation and replaces nonfinite output by 0.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    finiteMask = isfinite(x);
    y = zeros(size(x));
    if any(finiteMask)
        xf = x(finiteMask);
        xmin = min(xf);
        xmax = max(xf);
        den = xmax - xmin;
        if den > eps
            y(finiteMask) = (xf - xmin) ./ den;
        else
            y(finiteMask) = 0;
        end
    end
    y(~isfinite(y)) = 0;
    if wasColumn
        y = y(:);
    end
end

function s = vectorToString(v)
    if isempty(v)
        s = '[]';
    else
        s = ['[', sprintf('%.2f ', v), ']'];
        s = strrep(s, ' ]', ']');
    end
end


function B_setupBioSig(cfg)
% Load only the known official GDF reader and its required rs helper.
root=cfg.paths.BioSig;
assert(isfolder(root),'BioSig root folder not found: %s',root);
accessDir=fullfile(root,'share','matlab','t200_FileAccess');
rsDir=fullfile(root,'share','matlab','t250_ArtifactPreProcessingQualityControl');
assert(isfile(fullfile(accessDir,'sload.m')),'Official sload.m missing: %s',accessDir);
addpath(accessDir,'-end');
if isfile(fullfile(rsDir,'rs.m'))
    addpath(rsDir,'-end');
elseif isempty(which('rs'))
    error('Official BioSig rs.m not found: %s',rsDir);
end
assert(~isempty(which('sload')) && ~isempty(which('rs')),'BioSig GDF dependencies unavailable');
fprintf('BioSig sload ready: %s\\n',which('sload'));
fprintf('BioSig rs ready: %s\\n',which('rs'));
end

function b=C_equalWidthBoundaries(K,fs,cutoff)
assert(K>=2 && cutoff<fs/2,'Invalid K / residual cutoff');
% K signal modes across the same 0--cutoff range. The first 4Hz are
% common-preprocessed away, but this matches the TS-GC-EWD filter support.
interior=linspace(0,cutoff,K+1);
b=[interior fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

function [b,fellBack]=C_psdQuantileBoundaries(Xtrain,fs,K,cfg)
% Only TRAINING EEG is used; boundaries depend on spectral POWER but not
% coherence, trial-stability evidence, or class labels.
fellBack=false;
N=size(Xtrain,3);nfft=max(512,2^nextpow2(N));
f=(0:nfft/2)*fs/nfft;
mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
fb=f(mask);mass=zeros(1,numel(fb));
for i=1:size(Xtrain,1)
    F=fft(squeeze(Xtrain(i,:,:)),nfft,2);
    v=abs(F(:,1:nfft/2+1)).^2;
    mass=mass+sum(v(:,mask),1);
end
mass=max(mass,0)+eps;
cumulative=cumsum(mass)./sum(mass);
edges=zeros(1,K-1);
for ii=1:K-1
    [~,idx]=min(abs(cumulative-ii/K));
    edges(ii)=fb(idx);
end
% Strictly increasing, and no boundary placed at/beyond 40 Hz.
% If quantiles collide due to concentrated peaks, use a documented
% equal-width fall-back for the PSD-only control (no test-set access).
if any(diff([0 edges cfg.residualCutoffHz])<0.5)
    eq=C_equalWidthBoundaries(K,fs,cfg.residualCutoffHz);
    b=eq;fellBack=true;return
end
b=[0 edges cfg.residualCutoffHz fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

function [q,nAll]=E_memsTrial(x,cfg)
% Original Mandic/Rehman MEMD: channel count x #IMFs x #samples.
% x is ONLY one (channels x samples) trial, avoiding transductive pooling.
raw=memd(double(x.'),cfg.EmemdDirections,'stop');
assert(ndims(raw)==3 && size(raw,1)==size(x,1) && size(raw,3)==size(x,2), ...
    'Authentic MEMD return shape unexpectedly changed');
nAll=size(raw,2);assert(nAll-1>=cfg.EfixedK,'MEMD returned fewer than K non-residual IMFs');
% Select the K IMFs with greatest IN-BAND energy, independently per trial.
% Such selection can favor noise; this limitation is prespecified.
vals=zeros(1,nAll-1);cent=zeros(1,nAll-1);
for t=1:nAll-1
    s=squeeze(raw(:,t,:));[vals(t),cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,ord]=sortrows([-vals(:),cent(:)],[1 2]);
keep=ord(1:cfg.EfixedK);[~,a]=sort(cent(keep),'ascend');keep=keep(a);
q=permute(raw(:,keep,:),[1 3 2]);
end

function [q,nAll]=E_mvmdTrial(x,cfg)
% Original MVMD file was MVMD_ver1.m but declared MVMD_new internally.
% In this package it is renamed MVMD_new.m, with identical bytes.
[u,~,~]=MVMD_new(double(x),cfg.EmvmdAlpha,cfg.EmvmdTau, ...
    cfg.EfixedK,cfg.EmvmdDC,cfg.EmvmdInit,cfg.EmvmdTol);
assert(ndims(u)==3 && size(u,1)==cfg.EfixedK && ...
    size(u,2)==size(x,2) && size(u,3)==size(x,1), ...
    'Authentic MVMD return shape unexpectedly changed');
cent=zeros(1,cfg.EfixedK);
for t=1:cfg.EfixedK
    s=squeeze(u(t,:,:)).'; [~,cent(t)]=E_spectralDescriptor(s,cfg.fs,cfg.bandHz);
end
[~,a]=sort(cent,'ascend');
q=permute(u(a,:,:),[3 2 1]);nAll=cfg.EfixedK;
end

function [mass,cent]=E_spectralDescriptor(s,fs,band)
% s: channels x time, original multivariate IMF with no other-trial data
N=size(s,2);sp=abs(fft(s,[],2)).^2;freq=(0:floor(N/2))*fs/N;
sp=sp(:,1:numel(freq));ok=freq>=band(1) & freq<=band(2);
p=sum(sp(:,ok),1);f=freq(ok);mass=sum(p);
if mass<1e-15,cent=mean(band);else,cent=sum(f.*p)/mass;end
end

function [b,fallBack,anchors]=E_mewtMeanSpectrumBoundaries(Xtrain,cfg)
% Harmonised MEWT adaptation of Sadiq et al. (IEEE Access, 2019):
% shared MEAN CHANNEL MAGNITUDE SPECTRUM + multi-scale spectral peaks.
% No graph, no covariance, no trial stability, no TS-selected anchors.
% Independent training-only discovery; K = 2 fixed a priori for all four.
assert(cfg.EfixedK==2,'This frozen version supports K=2 only');
T=size(Xtrain,3);nfft=max(1024,2^nextpow2(T));
f=(0:nfft/2)*cfg.fs/nfft;mag=zeros(1,numel(f));
for i=1:size(Xtrain,1)
    z=abs(fft(squeeze(Xtrain(i,:,:)),nfft,2));
    mag=mag+mean(z(:,1:numel(f)),1);
end
mag=mag/(size(Xtrain,1)+eps);mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
freq=f(mask);a=mag(mask); a=a/(max(a)+eps);
% Independent power/magnitude-only scale-space evidence; NO TS anchor reuse.
win=[3 7 13];sc=zeros(numel(win),numel(a));
for t=1:numel(win),sc(t,:)=smoothdata(a,'gaussian',win(t));end
track=mean(sc,1);pk=find(track(2:end-1)>track(1:end-2) & ...
    track(2:end-1)>=track(3:end))+1;
fallBack=false;
if ~isempty(pk)
    [~,r]=sort(track(pk),'descend');pk=pk(r);
    chosen=[];
    for i=1:numel(pk)
        if isempty(chosen) || all(abs(freq(pk(i))-freq(chosen))>=cfg.EpeakSeparationHz)
            chosen(end+1)=pk(i); %#ok<AGROW>
        end
        if numel(chosen)==2,break;end
    end
else
    chosen=[];
end
if numel(chosen)~=2
    % Honest disclosed fallback; no inspection of held-out EEG.
    fallBack=true;anchors=[cfg.bandHz(1)+8 cfg.bandHz(2)-8];
    boundary=mean(cfg.bandHz);
else
    anchors=sort(freq(chosen));loc=find(freq>=anchors(1) & freq<=anchors(2));
    [~,j]=min(track(loc));boundary=freq(loc(j));
end
boundary=max(cfg.bandHz(1)+1,min(cfg.bandHz(2)-1,boundary));
b=[0,boundary,cfg.residualCutoffHz,cfg.fs/2];
assert(numel(b)==4 && all(diff(b)>0) && all(isfinite(b)));
end


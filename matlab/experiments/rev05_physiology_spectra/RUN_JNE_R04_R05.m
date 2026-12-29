function out=RUN_JNE_R04_R05(mode)
% R04/R05 revision: independent held-out physiological/spectral endpoints.
% Frozen R03 seven-channel partitions; no classifier or learner retraining.
% Source provenance and limitations are documented in SCIENTIFIC_PROTOCOL.md.
if nargin<1 || isempty(mode), mode='pilot'; end
mode=lower(char(mode)); assert(ismember(mode,{'pilot','full'}),'Use pilot or full.');
root=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(root,'FROZEN_BOUNDARIES.csv')),'Extract the entire package before running.');
cfg=EXPERIMENT_B_CONFIG();
base=getenv('TSGCEWD_DATA');assert(~isempty(base),'Set TSGCEWD_DATA to the data folder (docs/03_data.md)');
harm=base;
assert(isfolder(harm),'The data folder is not accessible: %s',harm);
cfg.paths.Chinese=fullfile(harm,'Chinese_Data');
cfg.paths.IVa=fullfile(harm,'IVa_Data');
cfg.paths.IV2a=fullfile(harm,'IV2a_Data','EEG_BCI_IV_2a');
cfg.paths.IV2aLabels=fullfile(harm,'IV2a_Data','true_labels');
cfg.paths.Netherlands=fullfile(harm,'Netherlands_Data');
bioCandidates={fullfile(base,'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit'),fullfile(base,'biosig-3.9.8-Windows-64bit'),fullfile(harm,'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit'),fullfile(harm,'biosig-3.9.8-Windows-64bit')};
found=false;for j=1:numel(bioCandidates)
    if isfile(fullfile(bioCandidates{j},'share','matlab','t200_FileAccess','sload.m')),cfg.paths.BioSig=bioCandidates{j};found=true;break;end
end
assert(found,'BioSig sload.m missing at the four verified candidate locations.');
for j=fieldnames(cfg.paths)',assert(isfolder(cfg.paths.(j{1})),'Dataset/tool directory missing: %s',cfg.paths.(j{1}));end
B_setupBioSig(cfg);
assert(strcmpi(which('sload'),fullfile(cfg.paths.BioSig,'share','matlab','t200_FileAccess','sload.m')),'Unexpected sload on MATLAB path.');
assert(startsWith(which('datestr'),matlabroot,'IgnoreCase',true),'MATLAB datestr is shadowed; restore default path.');
for nm={'pwelch','resample','filtfilt','butter','findpeaks','edfread','edfinfo'},assert(~isempty(which(nm{1})),'Missing MATLAB function: %s',nm{1});end
S=R03_readSubjects(fullfile(root,'SUBJECTS.csv'));
assert(height(S)==94&&numel(unique(S.Dataset+"_"+S.Subject))==94,'Subject manifest mismatch.');
D=R04_readFrozen(fullfile(root,'FROZEN_BOUNDARIES.csv'));
assert(height(D)==2820&&height(unique(D(:,{'Dataset','Subject','Repeat','Fold','Policy'})))==2820,'Frozen boundary manifest mismatch.');
assert(all(D.Repeat==1),'Only archived repeat 1 is permitted.');
policies=["FixedK2_Adaptive","Fixed13","PSD_K2","Fixed18","MEWT","AutoK"];
pilot=["Chinese_S201","IV2a_A01","IV2a_A02","IVa_aa","Netherlands_1"];
keys=S.Dataset+"_"+S.Subject;
if strcmp(mode,'pilot'),use=ismember(keys,pilot);assert(nnz(use)==5,'Pilot selection mismatch');else,use=true(height(S),1);end
out=fullfile(root,'R04_R05_RESULTS');if ~isfolder(out),mkdir(out);end
logFile=fullfile(out,['RUN_LOG_' upper(mode) '_' datestr(now,'yyyymmdd_HHMMSS') '.txt']);
diary(logFile);diary on;closeDiary=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('R04/R05 %s | MATLAB %s | %s\n',mode,version,computer);
release='R04_R05_v1.1';
try
% Check the result version before writing self-test or scientific outputs.
if ~isfile(fullfile(out,'FROZEN_BOUNDARIES.csv'))
    existing=dir(out); names=string({existing.name});
    assert(~any([existing.isdir] & ~ismember(names,[".",".."])),'Unversioned participant results exist. Use a new extracted folder.');
    copyfile(fullfile(root,'FROZEN_BOUNDARIES.csv'),out);
    copyfile(fullfile(root,'SOURCE_AUDIT.csv'),out);
    copyfile(fullfile(root,'SCIENTIFIC_PROTOCOL.md'),out);
    copyfile(fullfile(root,'SUBJECTS.csv'),out);
    save(fullfile(out,'RUN_CONFIG.mat'),'cfg','policies','release');
else
    prior=R04_readFrozen(fullfile(out,'FROZEN_BOUNDARIES.csv'));
    assert(isequaln(prior,D),'Existing results refer to a different frozen partition. Use a new extracted package.');
    locked=load(fullfile(out,'RUN_CONFIG.mat'),'release');assert(strcmp(locked.release,release),'Result version mismatch.');
end
    % Full run is permitted only after a completed pilot in THIS release.
    if strcmp(mode,'full')
        assert(isfile(fullfile(out,'PILOT_SUCCESS.txt')),'Complete and review this release pilot before full mode.');
        for j=1:numel(pilot), R04_verifyResult(fullfile(out,char(pilot(j))),release); end
    end
    marker=fullfile(out,[upper(mode) '_SUCCESS.txt']);if isfile(marker),delete(marker);end
    % Synthetic QA is independent of EEG and excluded from paper outcomes.
    R04_selftest(out,cfg);
    selected=find(use);
    for q=1:numel(selected)
        i=selected(q);ds=char(S.Dataset(i));sid=char(S.Subject(i));key=char(keys(i));
        final=fullfile(out,key);
        if isfolder(final)
            R04_verifyResult(final,release);fprintf('Reuse completed %s (%d/%d)\n',key,q,numel(selected));continue;
        end
        work=fullfile(out,['INCOMPLETE_' key]);
        if isfolder(work)
            backup=[work '_' datestr(now,'yyyymmdd_HHMMSS')];assert(~isfolder(backup),'Incomplete backup exists.');
            [ok,msg]=movefile(work,backup);assert(ok,'%s',msg);
        end
        mkdir(work);
        fprintf('\nR04/R05 %s (%d/%d)\n',key,q,numel(selected));
        R04_subject(root,work,cfg,ds,sid,D(D.Dataset==ds&D.Subject==sid,:),policies);
        fid=fopen(fullfile(work,'DONE.txt'),'wt');assert(fid>=0,'Cannot save completion marker');fprintf(fid,'%s\n',release);fclose(fid);
        R04_verifyResult(work,release);
        [ok,msg]=movefile(work,final);assert(ok,'%s',msg);
        fprintf('COMPLETED %s\n',key);R04_progress(out,S,release);
    end
    % Only final, validated subject folders count; no partial results are merged.
    R04_progress(out,S,release);
    for i=find(use)',R04_verifyResult(fullfile(out,char(keys(i))),release);end
    oldFailure=fullfile(out,['FAILURE_' upper(mode) '.txt']);if isfile(oldFailure),movefile(oldFailure,[oldFailure '.' datestr(now,'yyyymmdd_HHMMSS') '.resolved']);end
    marker=fullfile(out,[upper(mode) '_SUCCESS.txt']);fid=fopen(marker,'wt');assert(fid>=0,'Cannot create success marker');
    fprintf(fid,'%s: %d selected participant folders completed. Scientific QC and analysis still required.\n',mode,nnz(use));fclose(fid);
    fprintf('\nSUCCESS R04/R05 %s: %d/%d selected participants. ZIP this folder:\n%s\n',upper(mode),nnz(use),nnz(use),out);
catch ME
    fid=fopen(fullfile(out,['FAILURE_' upper(mode) '.txt']),'wt');
    if fid>=0,fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));fclose(fid);end
    fprintf(2,'Stopped safely. Preserve %s. Error: %s\n',out,ME.message);rethrow(ME);
end
end

function D=R04_readFrozen(file)
o=detectImportOptions(file,'TextType','string');
o=setvartype(o,{'Dataset','Subject','Policy','BoundarySource','BoundariesHz','PeakAnchorsHz','ArchiveRole','SourceArchive'},'string');
D=readtable(file,o);
end

function R04_verifyResult(folder,release)
assert(isfolder(folder)&&isfile(fullfile(folder,'DONE.txt')),'Incomplete participant folder: %s',folder);
assert(strcmp(strtrim(fileread(fullfile(folder,'DONE.txt'))),release),'Checkpoint version differs: %s',folder);
for f={'QC.csv','TRIAL_QC.csv','FROZEN_PARTITIONS.csv','SPECTRA.csv','PEAKS.csv','PARTITION_METRICS.csv','ANCHOR_SUPPORT.csv','PHYSIOLOGY_TRIALS.csv','PHYSIOLOGY_SENSORS.csv','OUTPUT_COUNTS.csv'}
    assert(isfile(fullfile(folder,f{1})),'Checkpoint missing %s: %s',f{1},folder);
end
Q=readtable(fullfile(folder,'QC.csv'),'TextType','string');assert(height(Q)==1&&Q.ArchivedTrials>0,'Invalid QC marker');
P=readtable(fullfile(folder,'FROZEN_PARTITIONS.csv'),'TextType','string');assert(height(P)==30,'Incomplete partition records');
C=readtable(fullfile(folder,'OUTPUT_COUNTS.csv'),'TextType','string');
expected=["QC.csv","TRIAL_QC.csv","FROZEN_PARTITIONS.csv","SPECTRA.csv","PEAKS.csv","PARTITION_METRICS.csv","ANCHOR_SUPPORT.csv","PHYSIOLOGY_TRIALS.csv","PHYSIOLOGY_SENSORS.csv"];
assert(all(ismember(expected,C.File))&&numel(unique(C.File))==height(C),'Checkpoint file inventory incomplete or duplicated');
if Q.Dataset=="IV2a"
    assert(all(ismember(["IV2A_MONTAGE_POSTCUE.csv","IV2A_MONTAGE_CONTEXT.csv"],C.File)),'IV2a montage audit missing');
end
for i=1:height(C)
    file=fullfile(folder,char(C.File(i)));assert(isfile(file),'Output missing: %s',file);
    info=dir(file);assert(info.bytes==C.Bytes(i),'Checkpoint size differs: %s',file);
end
end

function R04_progress(out,S,release)
r=cell(height(S),5);
for i=1:height(S)
    key=char(S.Dataset(i)+"_"+S.Subject(i));p=fullfile(out,key);
    if isfolder(p),R04_verifyResult(p,release);Q=readtable(fullfile(p,'QC.csv'),'TextType','string');r(i,:)={S.Dataset(i),S.Subject(i),true,Q.ArchivedTrials,Q.ContextTrials};
    else,r(i,:)={S.Dataset(i),S.Subject(i),false,NaN,NaN};end
end
R04_table(r,{'Dataset','Subject','Completed','ArchivedTrials','ContextTrials'},fullfile(out,'PROGRESS.csv'));
end

function R04_subject(root,out,cfg,ds,sid,D,policies)
name=[ds '_' sid];refdir=fullfile(root,'references',name);
cfg.montageAuditDir=out;
A=readtable(fullfile(refdir,'fold_assignments.csv'),'TextType','string');
T0=readtable(fullfile(refdir,'included_trials.csv'),'TextType','string');
[X,y,fs,T,labels]=R03_load(cfg,ds,sid);y=double(y(:));N=numel(y);
assert(height(T)==height(T0)&&isequal(T.Properties.VariableNames,T0.Properties.VariableNames),'Archived trial table differs: %s',name);
for j=1:width(T),col=T.Properties.VariableNames{j};assert(isequal(string(T.(col)),string(T0.(col))),'Archived trial mismatch: %s %s',name,col);end
A=sortrows(A,'TrialIndex');assert(height(A)==N&&all(A.Repeat==1)&&isequal(A.TrialIndex(:),(1:N)')&&isequal(A.Label(:),y)&&all(ismember(A.Fold,1:5)),'Archive fold or class alignment differs.');
assert(height(D)==30&&all(ismember(D.Policy,policies)),'Missing archived partitions');
ix=B_findCommon(labels,cfg.commonChannels,name);X=X(:,ix,:);assert(size(X,3)==round(3*fs)&&all(isfinite(X(:))),'Invalid native post-cue epoch.');
for k=1:5,assert(numel(unique(y(A.Fold==k)))==2&&numel(unique(y(A.Fold~=k)))==2,'Archived fold lacks class.');end
fprintf('Verified %d archived trial identities; native rate %.0f Hz.\n',N,fs);
% No use of 4-40-Hz preprocessing here: IRASA on native archived post-cue EEG.
% Each trial/channel estimated once, then train/test spectra aggregated separately.
[f,P,FRA]=R04_irasa(X,fs);clear X;
% Extended physiology context is independent of spectral fitting (same trial IDs).
[Xnative,Xphys,contextOK,ctxReason,tmin,tmax]=R04_context(cfg,ds,sid,T,y,fs);
contextMap=zeros(N,1);contextMap(contextOK)=1:nnz(contextOK);
if strcmp(ds,'Netherlands'),phase=repmat("Feedback",N,1);phase(T.Run==0)="Calibration";groups=["All","Calibration","Feedback"];
elseif strcmp(ds,'IV2a'),phase=string(T.Session);groups=["All","T","E"];
else,phase=repmat("PostCueOnly",N,1);groups="All";end
if strcmp(ds,'Chinese'),phase(:)="Chinese";end
if strcmp(ds,'IVa'),phase(:)="HandFoot";end
TQ=table((1:N)',y,A.Fold,phase,contextOK,'VariableNames',{'ArchivedTrialIndex','Label','Fold','RecordingStratum','ContextEligible'});
writetable([T TQ],fullfile(out,'TRIAL_QC.csv'));
writetable(D,fullfile(out,'FROZEN_PARTITIONS.csv'));
R04_table({string(ds),string(sid),fs,N,nnz(contextOK),nnz(~contextOK),string(ctxReason),tmin,tmax,nnz(y==1),nnz(y==2)}, ...
    {'Dataset','Subject','NativeHz','ArchivedTrials','ContextTrials','NoContextTrials','ContextStatus','SourceEpochStart','SourceEpochEnd','Class1','Class2'},fullfile(out,'QC.csv'));
regions={ 'MotorC3C4',[3 5]; 'FrontoCentral',[1 2]; 'MidlineCz',4; 'CentroParietal',[6 7]; 'C3',3; 'C4',5};
bandNames=["Mu","Beta"];bands=[8 13;13 30];
specRows=cell(0,12);peakRows=cell(0,15);partRows=cell(0,29);anchorRows=cell(0,18);
physRows=cell(0,30);sensorRows=cell(0,21);
for k=1:5
    tr=find(A.Fold~=k);te=find(A.Fold==k);
    DD=D(D.Fold==k,:);assert(height(DD)==6,'Missing fold policies');
    % Primary physiological component selection: training-only original total PSD,
    % averaged at C3/C4; independently estimated peak support is a separate endpoint.
    trainMotor=R04_meanSpectrum(P,tr,[3 5]);
    for gi=1:numel(groups)
        g=groups(gi);if g=="All",itr=tr;ite=te;else,itr=tr(phase(tr)==g);ite=te(phase(te)==g);end
        if numel(itr)<5||numel(ite)<5
            fprintf('QC: insufficient trials for spectral stratum %s fold %d: %d/%d\n',g,k,numel(itr),numel(ite));
            continue;
        end
        for ri=1:size(regions,1)
            reg=string(regions{ri,1});rc=regions{ri,2};
            pt=R04_meanSpectrum(P,itr,rc);at=R04_meanSpectrum(FRA,itr,rc);
            pe=R04_meanSpectrum(P,ite,rc);ae=R04_meanSpectrum(FRA,ite,rc);
            dt=10*log10(max(pt,realmin)./max(at,realmin));de=10*log10(max(pe,realmin)./max(ae,realmin));
            splits=["Train","HeldOut"];nset=[numel(itr),numel(ite)];ps={pt,pe};as={at,ae};dspec={dt,de};
            for si=1:2
                p=ps{si};ap=as{si};d=dspec{si};
                for l=1:numel(f),specRows(end+1,:)={string(ds),string(sid),k,g,reg,splits(si),nset(si),f(l),p(l),ap(l),p(l)-ap(l),d(l)};end %#ok<AGROW>
                % Sensitivity thresholds do not change primary (2 dB) selection.
                for th=[1 2 3]
                    for ib=1:2
                        [pk,pdb,prom,widthHz,nPeaks]=R04_peak(f,d,bands(ib,:),ib,th);
                        peakRows(end+1,:)={string(ds),string(sid),k,g,reg,splits(si),nset(si),bandNames(ib),th,isfinite(pk),pk,pdb,prom,widthHz,nPeaks}; %#ok<AGROW>
                    end
                end
            end
            for ib=1:2
                band=bands(ib,:);bm=R04_bandMask(f,band,ib);
                [pkTr,pkTrDb]=R04_peak(f,dt,band,ib,2);[pkTe,pkTeDb]=R04_peak(f,de,band,ib,2);
                for pi=1:numel(policies)
                    pol=policies(pi);r=DD(DD.Policy==pol,:);assert(height(r)==1,'Policy missing');
                    b=R04_vector(r.BoundariesHz);anc=R04_vector(r.PeakAnchorsHz);K=r.Ksignal;
                    assert(numel(b)==K+2&&all(diff(b)>0)&&b(1)==0&&b(end-1)==40&&b(end)==50,'Invalid frozen boundaries.');
                    H2=buildTightFilters(f,b,100,1.50).^2;
                    bt=R04_weights(H2,pt,bm);be=R04_weights(H2,pe,bm);assert(all(isfinite(bt))&&all(isfinite(be)),'No measurable canonical-band PSD');[~,mBand]=max(bt(1:K));
                    cap=be(mBand);oracle=max(be(1:K));
                    mPeak=NaN;peakCap=NaN;peakOracle=NaN;peakSplit=NaN;distAnchor=NaN;distBound=NaN;anchorExcess=NaN;
                    if isfinite(pkTr)
                        w=R04_weights(H2,max(pt-at,0),abs(f-pkTr)<=1);
                        if all(isfinite(w)),[~,mPeak]=max(w(1:K));end
                    end
                    if isfinite(pkTe)
                        w=R04_weights(H2,max(pe-ae,0),abs(f-pkTe)<=1);
                        if all(isfinite(w)),peakOracle=max(w(1:K));peakSplit=1-max(w);if isfinite(mPeak),peakCap=w(mPeak);end,end
                        distBound=min(abs(b(2:end-2)-pkTe));
                        if ~isempty(anc),[distAnchor,ia]=min(abs(anc-pkTe));if anc(ia)>=6&&anc(ia)<=30,anchorExcess=interp1(f,de,anc(ia),'linear');end,end
                    end
                    partRows(end+1,:)={string(ds),string(sid),k,g,reg,bandNames(ib),pol,K,r.Fallback,numel(itr),numel(ite),b(2),pkTr,pkTrDb,pkTe,pkTeDb,mBand,cap,oracle,1-max(be),mPeak,peakCap,peakOracle,peakSplit,distAnchor,distBound,anchorExcess,r.ArchiveRole,r.BoundariesHz}; %#ok<AGROW>
                end
            end
            % All learned anchors, including unsupported/edge anchors, are retained.
            [~,loc]=R04_findPeaks(f,de,2);
            for pi=1:numel(policies)
                r=DD(DD.Policy==policies(pi),:);anc=R04_vector(r.PeakAnchorsHz);
                for ai=1:numel(anc)
                    a=anc(ai);evalOK=a>=6&&a<=30;db=NaN;raw=NaN;bg=NaN;dist=NaN;nearest=NaN;support=NaN;
                    if evalOK
                        db=interp1(f,de,a,'linear');raw=interp1(f,pe,a,'linear');bg=interp1(f,ae,a,'linear');
                        if ~isempty(loc),[dist,ii]=min(abs(loc-a));nearest=loc(ii);end
                        support=double(db>=2&&isfinite(dist)&&dist<=1);
                    end
                    anchorRows(end+1,:)={string(ds),string(sid),k,g,reg,policies(pi),r.Ksignal,r.Fallback,ai,a,evalOK,raw,bg,db,nearest,dist,support,numel(ite)}; %#ok<AGROW>
                end
            end
        end
    end
    % Actual decomposed physiology using exactly the frozen filter bank. The
    % extended context is applied to held-out trials only. No classifier is fit.
    eligible=te(contextOK(te));
    if ~isempty(eligible)
        ii=contextMap(eligible);Y=Xphys(ii,:,:);Yn=Xnative(ii,:,:);
        t=-1.5+(0:size(Y,3)-1)/100;tn=-1.5+(0:size(Yn,3)-1)/fs;
        maskB=t>=-0.75-1e-8&t< -0.25-1e-8;maskT=t>=0.5-1e-8&t<2.5-1e-8;
        mbn=tn>=-0.75-1e-8&tn< -0.25-1e-8;mtn=tn>=0.5-1e-8&tn<2.5-1e-8;
        assert(nnz(maskB)==50&&nnz(maskT)==200,'100-Hz physiological windows changed');
        [rawB,rawT,nativeB,nativeT]=deal(cell(1,2));
        for ib=1:2
            [rawB{ib},rawT{ib}]=R04_windowPower(Y,100,bands(ib,:),maskB,maskT);
            [nativeB{ib},nativeT{ib}]=R04_windowPower(Yn,fs,bands(ib,:),mbn,mtn);
        end
        for pi=1:numel(policies)
            pol=policies(pi);r=DD(DD.Policy==pol,:);b=R04_vector(r.BoundariesHz);K=r.Ksignal;
            modes=applyTSGCEWDFilterBank(Y,100,b);
            assert(size(modes,4)==K+1&&all(isfinite(modes(:))),'Bad physiological modes');
            H2=buildTightFilters(f,b,100,1.50).^2;
            for ib=1:2
                bm=R04_bandMask(f,bands(ib,:),ib);w=R04_weights(H2,trainMotor,bm);assert(all(isfinite(w)),'No measurable training-band PSD');[~,sel]=max(w(1:K));
                rb=rawB{ib};rt=rawT{ib};nb=nativeB{ib};nt=nativeT{ib};rd=R04_db(rb,rt);nd=R04_db(nb,nt);
                for im=1:K+1
                    [bp,pp]=R04_windowPower(modes(:,:,:,im),100,bands(ib,:),maskB,maskT);
                    db=R04_db(bp,pp);ratB=R04_ratio(bp,rb);ratT=R04_ratio(pp,rt);
                    for j=1:numel(eligible)
                        id=eligible(j);cls=y(id);if cls==1,c=5;ip=3;else,c=3;ip=5;end
                        rv=rd(j,c)-rd(j,ip);nv=nd(j,c)-nd(j,ip);mv=db(j,c)-db(j,ip);
                        ratio=[ratB(j,3) ratB(j,5) ratT(j,3) ratT(j,5)];
                        support=all(isfinite(ratio))&&all(ratio>=0.05);
                        physRows(end+1,:)={string(ds),string(sid),k,id,cls,phase(id),bandNames(ib),pol,K,r.Fallback,im,im==sel,im==K+1,rd(j,3),rd(j,5),nd(j,3),nd(j,5),db(j,3),db(j,5),rv,nv,mv,mv-rv,abs(mv-rv),ratio(1),ratio(2),ratio(3),ratio(4),support,b(2)}; %#ok<AGROW>
                    end
                    % Sensor-level records for topographic QC, preserving classes and strata.
                    for g=unique(phase(eligible))'
                        for cls=1:2
                            hit=phase(eligible)==g & y(eligible)==cls;if ~any(hit),continue;end
                            for e=1:7
                                good=hit & isfinite(ratB(:,e)) & isfinite(ratT(:,e)) & ratB(:,e)>=0.05 & ratT(:,e)>=0.05;
                                sensorRows(end+1,:)={string(ds),string(sid),k,g,cls,bandNames(ib),pol,K,im,im==sel,im==K+1,string(cfg.commonChannels{e}),nnz(hit),nnz(good),mean(rd(hit,e),'omitnan'),mean(nd(hit,e),'omitnan'),mean(db(hit,e),'omitnan'),mean(ratB(hit,e),'omitnan'),mean(ratT(hit,e),'omitnan'),mean(db(good,e),'omitnan'),b(2)}; %#ok<AGROW>
                            end
                        end
                    end
                end
            end
            clear modes;
        end
    end
    fprintf('  Completed held-out fold %d/5: %d spectral trials; %d context trials\n',k,numel(te),numel(eligible));
end
% Save actual scientific results with explicitly named columns.
R04_table(specRows,{'Dataset','Subject','Fold','Stratum','Region','Split','NTrials','FrequencyHz','TotalPSD','AperiodicPSD','SignedExcessPSD','ExcessDB'},fullfile(out,'SPECTRA.csv'));
R04_table(peakRows,{'Dataset','Subject','Fold','Stratum','Region','Split','NTrials','Band','ThresholdDB','Detected','PeakHz','ExcessDB','ProminenceDB','HalfProminenceWidthHz','NDetectedInBand'},fullfile(out,'PEAKS.csv'));
R04_table(partRows,{'Dataset','Subject','Fold','Stratum','Region','Band','Policy','Ksignal','Fallback','NTrain','NTest','FirstBoundaryHz','TrainPeakHz','TrainPeakDB','TestPeakHz','TestPeakDB','TrainingBandMode','HeldOutBandCapture','OracleBandCapture','BandSplitFraction','TrainingPeakMode','HeldOutPeakCapture','OraclePeakCapture','PeakSplitFraction','NearestAnchorDistanceHz','NearestInternalBoundaryDistanceHz','NearestAnchorExcessDB','ArchiveRole','BoundariesHz'},fullfile(out,'PARTITION_METRICS.csv'));
R04_table(anchorRows,{'Dataset','Subject','Fold','Stratum','Region','Policy','Ksignal','Fallback','AnchorIndex','AnchorHz','Evaluable','TotalPSD','AperiodicPSD','ExcessDB','NearestIndependentPeakHz','DistanceHz','Supported','NHeldOut'},fullfile(out,'ANCHOR_SUPPORT.csv'));
R04_table(physRows,{'Dataset','Subject','Fold','ArchivedTrialIndex','Label','RecordingStratum','Band','Policy','Ksignal','Fallback','Mode','TrainingSelected','Residual','Raw100_C3_DB','Raw100_C4_DB','Native_C3_DB','Native_C4_DB','Mode_C3_DB','Mode_C4_DB','Raw100LateralDB','NativeLateralDB','ModeLateralDB','SignedErrorDB','AbsTrialErrorDB','BaselineRatioC3','BaselineRatioC4','TaskRatioC3','TaskRatioC4','PowerSupportOK','FirstBoundaryHz'},fullfile(out,'PHYSIOLOGY_TRIALS.csv'));
R04_table(sensorRows,{'Dataset','Subject','Fold','RecordingStratum','Label','Band','Policy','Ksignal','Mode','TrainingSelected','Residual','Electrode','NTrials','NSupported','Raw100MeanDB','NativeMeanDB','ModeMeanDB','BaselinePowerRatio','TaskPowerRatio','SupportedModeMeanDB','FirstBoundaryHz'},fullfile(out,'PHYSIOLOGY_SENSORS.csv'));
assert(~isempty(specRows)&&~isempty(partRows)&&~isempty(peakRows),'Incomplete spectral outputs');
% Exactly one selected signal mode per held-out eligible trial/band/policy.
if nnz(contextOK)>0
    assert(nnz(cell2mat(physRows(:,12)))==nnz(contextOK)*2*numel(policies),'Incomplete or duplicated selected-mode trial records');
else,assert(isempty(physRows),'Unexpected physiology without context');end
% Every primary participant has the complete five-fold x six-region x two-band x six-policy table.
pr=strcmp(string(partRows(:,4)),"All");assert(nnz(pr)==5*size(regions,1)*2*numel(policies),'Incomplete primary partition metrics');
files=dir(fullfile(out,'*.csv'));c=cell(numel(files),2);for j=1:numel(files),c(j,:)={string(files(j).name),files(j).bytes};end
R04_table(c,{'File','Bytes'},fullfile(out,'OUTPUT_COUNTS.csv'));
end

function [f,P,FRA]=R04_irasa(X,fs)
% IRASA implementation: paired h and 1/h resampling; fixed numerical sample
% rate and sample window, reciprocal frequency warping; geometric mean then
% median over pairs. This is not specparam or a source-separation method.
[n,nc,N]=size(X);assert(N==round(3*fs)&&fs>=100&&all(isfinite(X(:))),'Unexpected native spectral data');
Z=reshape(permute(double(X),[3 2 1]),N,[]);Z=Z-mean(Z,1);
w=hann(round(1.5*fs),'periodic');ov=floor(numel(w)/2);nfft=round(4*fs);
[raw,ff]=pwelch(Z,w,ov,nfft,fs,'onesided');keep=ff>=5-1e-9&ff<=31+1e-9;f=ff(keep)';raw=raw(keep,:);
assert(numel(f)==105&&all(abs(diff(f)-0.25)<1e-8),'IRASA frequency-grid mismatch.');
h=1.10:0.05:1.50;assert(max(f)*max(h)<fs/2,'IRASA evaluated upper frequency exceeds Nyquist');
g=zeros(numel(f),size(Z,2),numel(h));
for j=1:numel(h)
    [p,q]=rat(h(j),1e-10);up=resample(Z,p,q);dn=resample(Z,q,p);
    assert(size(up,1)>=numel(w)&&size(dn,1)>=numel(w),'Insufficient IRASA window');
    U=pwelch(up,w,ov,nfft,fs,'onesided');L=pwelch(dn,w,ov,nfft,fs,'onesided');
    g(:,:,j)=sqrt(max(U(keep,:),0)).*sqrt(max(L(keep,:),0));
    clear up dn U L;
end
fr=median(g,3);assert(all(isfinite(raw(:)))&&all(isfinite(fr(:)))&&all(raw(:)>=0)&&all(fr(:)>=0),'Invalid IRASA PSD');
P=permute(reshape(raw,numel(f),nc,n),[3 2 1]);FRA=permute(reshape(fr,numel(f),nc,n),[3 2 1]);
end

function p=R04_meanSpectrum(P,ids,ch)
p=reshape(mean(mean(P(ids,ch,:),1),2),1,[]);assert(all(isfinite(p))&&all(p>=0),'Invalid mean PSD');
end
function [pk,db,prom,w,n]=R04_peak(f,d,band,ib,threshold)
[pp,loc,width,pr]=R04_findPeaks(f,d,threshold);
mask=R04_bandMask(loc,band,ib);idx=find(mask);n=numel(idx);pk=NaN;db=NaN;prom=NaN;w=NaN;
if n>0,[~,ii]=max(pp(idx));j=idx(ii);pk=loc(j);db=pp(j);prom=pr(j);w=width(j);end
end
function [pp,loc,width,pr]=R04_findPeaks(f,d,threshold)
% MATLAB's MinPeakHeight requires a point strictly above the threshold.
% A valid no-peak outcome is not a warning or an error; retain frozen thresholds.
assert(numel(f)==numel(d)&&all(isfinite(f(:)))&&all(isfinite(d(:)))&&all(diff(f(:))>0),'Invalid peak input');
pp=zeros(0,1);loc=pp;width=pp;pr=pp;
if numel(d)<3||~any(d(:)>threshold),return;end
[pp,loc,width,pr]=findpeaks(d(:),f(:),'MinPeakHeight',threshold,'MinPeakProminence',threshold);
end
function m=R04_bandMask(f,b,ib)
if ib==1,m=f>=b(1)&f<=b(2);else,m=f>b(1)&f<=b(2);end
end
function v=R04_vector(s)
v=sscanf(strrep(strrep(char(s),'[',''),']',''),'%f')';
end
function w=R04_weights(H2,p,mask)
if ~any(mask)||sum(p(mask))<=0,w=nan(size(H2,1),1);return;end
w=H2(:,mask)*p(mask)'/sum(p(mask));assert(all(isfinite(w))&&all(w>=-1e-10)&&abs(sum(w)-1)<1e-8,'Filter power-share invariant failed');
end

function [Xnative,Xphys,ok,reason,tmin,tmax]=R04_context(cfg,ds,sid,T,y,fs)
% Use the same original cue metadata, not fabricated baselines. Same 5-s
% context as Experiment 13, but new archived Experiment 7 held-out folds.
N=height(T);ok=false(N,1);Xnative=[];Xphys=[];tmin=NaN;tmax=NaN;
if strcmp(ds,'IVa'),reason='Different right-hand/foot task; no bilateral left/right ERD endpoint';return;end
cc=cfg;cc.epochSec=[-1.5 3.5];cc.epochStartSec=-1.5;cc.epochEndSec=3.5;cc.contextOnly=true;
if strcmp(ds,'Chinese')
    file=fullfile(cfg.paths.Chinese,[sid '_MI_left_right_clean.mat']);Z=load(file,'times_sec');
    assert(isfield(Z,'times_sec'),'Chinese time axis missing');t=double(Z.times_sec(:));tmin=min(t);tmax=max(t);
    if tmin> -1.5+1e-8||tmax<3.5-1/fs-1e-8
        reason='No complete verified -1.5 to 3.5 s cue-relative context in cleaned file';return;
    end
    % Explicit trial-specific finite-channel QC rather than forcing all
    % Chinese trials to have a baseline. The known post-cue IDs remain fixed.
    Z=load(file,'X','y','fs','chanlabels','times_sec');yy=double(Z.y(:));labs=B_normalizeLabels(Z.chanlabels);ix=B_findCommon(labs,cfg.commonChannels,['Chinese context ' sid]);
    xx=double(Z.X);sz=size(xx);
    if sz(1)==numel(yy)&&sz(3)==numel(labs),xx=permute(xx,[1 3 2]);
    elseif sz(1)==numel(yy)&&sz(2)==numel(labs),xx=xx;
    elseif sz(3)==numel(yy)&&sz(1)==numel(labs),xx=permute(xx,[3 1 2]);
    elseif sz(2)==numel(yy)&&sz(1)==numel(labs),xx=permute(xx,[2 1 3]);else,error('Invalid Chinese context dimensions');end
    tt=double(Z.times_sec(:));ind=find(tt>=-1.5-1e-8&tt<3.5-1e-8);assert(numel(ind)==round(5*fs),'Chinese context time length mismatch');
    ids=double(T.TrialID);assert(isequal(yy(ids),y),'Chinese context labels changed.');
    Xc=xx(ids,ix,ind);ok=all(isfinite(Xc),[2 3]);Xnative=Xc(ok,:,:);clear xx Xc Z;
else
    [Xc,yc,fsc,Tc,lab]=R03_load(cc,ds,sid);assert(fsc==fs,'Context sampling-rate mismatch');
    ix=B_findCommon(lab,cfg.commonChannels,[ds ' context ' sid]);
    [found,loc]=ismember(R04_keys(T,ds),R04_keys(Tc,ds));ok=found;
    assert(numel(unique(R04_keys(Tc,ds)))==height(Tc),'Duplicate context trial IDs');
    if any(ok),assert(isequal(double(yc(loc(ok))),y(ok)),'Context labels do not match archived trial IDs');end
    Xnative=Xc(loc(ok),ix,:);clear Xc;
    tmin=-1.5;tmax=3.5-1/fs;
end
if ~any(ok),reason='No eligible finite extended-context archived trials';return;end
assert(size(Xnative,1)==nnz(ok)&&size(Xnative,2)==7&&size(Xnative,3)==round(5*fs)&&all(isfinite(Xnative(:))),'Invalid physiological context');
[Xphys,~,~]=B_commonPreprocess(Xnative,y(ok),fs,T(ok,:),cc);
assert(size(Xphys,3)==500,'Physiology context resampling length mismatch');reason='Verified cue-relative extended context; nonfinite/out-of-range trials excluded';
end
function k=R04_keys(T,ds)
if strcmp(ds,'IV2a'),k=string(T.Session)+"_"+string(T.TrialID);
elseif strcmp(ds,'Netherlands'),k=string(T.Run)+"_"+string(T.OriginalTrial);
else,k=string(T.TrialID);end
end
function [bp,pp]=R04_windowPower(X,fs,band,mb,mt)
[n,nc,nt]=size(X);assert(numel(mb)==nt&&numel(mt)==nt&&any(mb)&&any(mt),'Physiology masks mismatch');
[b,a]=butter(4,band/(fs/2),'bandpass');Z=reshape(permute(X,[3 2 1]),nt,[]);Z=filtfilt(b,a,double(Z));Z=permute(reshape(Z,nt,nc,n),[3 2 1]);
bp=mean(Z(:,:,mb).^2,3);pp=mean(Z(:,:,mt).^2,3);
assert(all(isfinite(bp(:)))&&all(isfinite(pp(:)))&&all(bp(:)>=0)&&all(pp(:)>=0),'Invalid physiological band powers');
end
function d=R04_db(b,p)
d=nan(size(b));good=isfinite(b)&isfinite(p)&b>0&p>0;d(good)=10*(log10(p(good))-log10(b(good)));
end
function r=R04_ratio(p,ref)
r=nan(size(p));good=isfinite(p)&isfinite(ref)&ref>0;r(good)=p(good)./ref(good);
end
function R04_table(rows,names,file)
assert(size(rows,2)==numel(names),'Output column mismatch: %s',file);
if isempty(rows)
    % Header-only file is explicit, not an invented zero result.
    fid=fopen(file,'wt');assert(fid>=0,'Cannot write %s',file);fprintf(fid,'%s\n',strjoin(names,','));fclose(fid);
else
    T=cell2table(rows,'VariableNames',names);writetable(T,file);
end
end

function R04_selftest(out,cfg)
% Fixed illustrative positive and noise-only controls. These are code QA,
% not a new synthetic benchmark and not evidence about real EEG.
state=rng;rng(20261213,'twister');restore=onCleanup(@()rng(state)); %#ok<NASGU>
fs=250;N=3*fs;n=32;tt=(0:N-1)/fs;fr=min(0:N-1,N-(0:N-1));scale=1./sqrt(max(fr,1));
X=zeros(n,2,N);Z=X;
for i=1:n
    for j=1:2
        noise=real(ifft(fft(randn(1,N)).*scale));noise=noise/std(noise);
        Z(i,j,:)=noise;X(i,j,:)=noise+2.4*sin(2*pi*10*tt+2*pi*rand)+1.8*sin(2*pi*22*tt+2*pi*rand);
    end
end
[f,P,A]=R04_irasa(X,fs);d=10*log10(R04_meanSpectrum(P,1:n,1:2)./max(R04_meanSpectrum(A,1:n,1:2),realmin));
[mu,mudb]=R04_peak(f,d,[8 13],1,2);[be,bedb]=R04_peak(f,d,[13 30],2,2);
assert(isfinite(mu)&&isfinite(be)&&abs(mu-10)<=1&&abs(be-22)<=1,'IRASA positive-control peak test failed; do not interpret EEG results.');
[~,Pn,An]=R04_irasa(Z,fs);dn=10*log10(R04_meanSpectrum(Pn,1:n,1:2)./max(R04_meanSpectrum(An,1:n,1:2),realmin));
[mun,mundb]=R04_peak(f,dn,[8 13],1,2);[ben,bendb]=R04_peak(f,dn,[13 30],2,2);
H=buildTightFilters(0:0.25:50,[0 13 40 50],100,1.50);err=max(abs(sum(H.^2,1)-1));assert(err<1e-10,'Tight frame QA failed');
R04_table({"Oscillations",10,22,mu,be,mudb,bedb,err;"NoiseOnly",NaN,NaN,mun,ben,mundb,bendb,err}, ...
{'Control','TrueMuHz','TrueBetaHz','DetectedMuHz','DetectedBetaHz','MuExcessDB','BetaExcessDB','FilterPowerSumError'},fullfile(out,'SELFTEST.csv'));
fprintf('IRASA positive control: %.2f and %.2f Hz; filter QA passed. Noise-only estimates saved separately.\n',mu,be);
% Regression test the exact preprocessing interface that failed in v1.0,
% including 250/512 Hz resampling, identity-rate path, single eligible trial,
% filter application and physiological output dimensions. No real EEG used.
cc=cfg;cc.epochSec=[-1.5 3.5];cc.epochStartSec=-1.5;cc.epochEndSec=3.5;
rows=cell(0,6);
for rate=[100 250 512]
    for nt=[1 3]
        tt=-1.5+(0:5*rate-1)/rate;xx=zeros(nt,7,numel(tt));
        for ii=1:nt
            for jj=1:7
                xx(ii,jj,:)=sin(2*pi*10*tt+jj/10)+0.4*sin(2*pi*22*tt+ii/10);
            end
        end
        yy=1+mod((1:nt)',2);T=table((1:nt)','VariableNames',{'TrialID'});
        [xp,yp,Tp]=B_commonPreprocess(xx,yy,rate,T,cc);
        assert(isequal(size(xp),[nt 7 500])&&all(isfinite(xp(:)))&&isequal(yp,yy)&&isequal(Tp,T),'Context preprocessing regression failed');
        modes=applyTSGCEWDFilterBank(xp,100,[0 13 40 50]);
        assert(isequal(size(modes),[nt 7 500 3])&&all(isfinite(modes(:))),'Context filter regression failed');
        t=-1.5+(0:499)/100;mb=t>=-0.75-1e-8&t< -0.25-1e-8;mt=t>=0.5-1e-8&t<2.5-1e-8;
        [pb,pt]=R04_windowPower(modes(:,:,:,2),100,[13 30],mb,mt);
        dd=R04_db(pb,pt);assert(all(isfinite(dd(:)))&&isequal(size(dd),[nt 7]),'Context power regression failed');
        rows(end+1,:)={rate,nt,size(xp,3),nnz(mb),nnz(mt),true}; %#ok<AGROW>
    end
end
[pp,loc,w,pr]=R04_findPeaks(1:5,[0 1 2 1 0],2);
assert(isempty(pp)&&isempty(loc)&&isempty(w)&&isempty(pr),'No-peak guard regression failed');
[pp,loc]=R04_findPeaks(1:5,[0 1 4 1 0],2);
assert(isequal(pp,4)&&isequal(loc,3),'Peak guard positive regression failed');
R04_table(rows,{'NativeHz','Trials','OutputSamples','BaselineSamples','TaskSamples','Passed'},fullfile(out,'SELFTEST_CONTEXT.csv'));
fprintf('Context preprocessing regression and no-peak guard passed.\n');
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
% Post-cue archive must retain both classes. Extended context is an optional
% subset: zero/one-class context does not invalidate archived spectral trials.
if isfield(cfg,'contextOnly')&&cfg.contextOnly
    assert(all(ismember(y,[1 2])),'Invalid context labels');
else
    assert(numel(unique(y))==2 && all(ismember(y,[1 2])),'Binary labels must be 1,2');
end
end

function [X,y,T]=B_commonPreprocess(X,y,fs,T,cfg)
% Fixed resampling of EACH EPOCH (not the continuous EEG); anti-alias FIR in resample.
assert(nargin==5,'B_commonPreprocess requires X, y, native fs, trial table, cfg.');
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
fprintf('%s common EEG channel mapping: %s\n',where,strjoin(wanted,', '));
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
    R04_auditIV2aMontage(Htrain,Htest,subject,cfg);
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

    contextOnly=isfield(cfg,'contextOnly')&&cfg.contextOnly;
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
        if idx(1)<1 || idx(end)>size(rawTrain,1)
            assert(contextOnly,'%s T trial %d epoch out of range.',subject,trialID);
            Q(trialID,6)={'DroppedOutOfRangeContext'};
            continue;
        end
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
        if idx(1)<1 || idx(end)>size(rawTest,1)
            assert(contextOnly,'%s E trial %d epoch out of range.',subject,trialID);
            Q(trialID+288,6)={'DroppedOutOfRangeContext'};
            continue;
        end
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

    if ~contextOnly
        assert(numel(unique(yTrain))==2 && numel(unique(yTest))==2, ...
            'Binary classes missing after quality control in %s',subject);
    end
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

function R04_auditIV2aMontage(Htrain,Htest,subject,cfg)
% Audit both original GDF headers against the documented recording order.
% Generic EEG-number labels are not anatomical evidence. The frozen mapping
% remains unchanged; an actual named-channel contradiction is fatal.
expected=upper(string(cfg.iv2aChannels(:)));headers={Htrain,Htest};sessions=["T","E"];
contextOnly=isfield(cfg,'contextOnly')&&cfg.contextOnly;
rows=cell(0,7);
for j=1:2
    H=headers{j};original=repmat("",cfg.nEEG,1);
    if isfield(H,'Label')&&~isempty(H.Label)
        raw=string(H.Label);
        if ischar(H.Label),raw=string(cellstr(H.Label));end
        raw=raw(:);assert(numel(raw)>=cfg.nEEG,'IV2a header has fewer labels than EEG channels');
        original=raw(1:cfg.nEEG);
    end
    names=regexprep(upper(strtrim(original)),'^EEG[-_ ]*','');
    recognized=~ismissing(names)&ismember(names,expected);
    assert(all(names(recognized)==expected(recognized)),'IV2a %s %s named electrode contradicts documented order',subject,sessions(j));
    if all(recognized)
        fprintf('IV2a %s %s: all 22 anatomical labels match documented order.\n',subject,sessions(j));
    else
        fprintf('IV2a %s %s: %d/22 anatomical labels matched; remaining channels use documented positional order (not independently verified by header).\n',subject,sessions(j),nnz(recognized));
    end
    for i=1:cfg.nEEG
        status="DocumentedPositionOnly";if recognized(i),status="HeaderNameMatched";end
        rows(end+1,:)={string(subject),sessions(j),i,original(i),expected(i),status,ismember(i,cfg.commonIndexIV2a)}; %#ok<AGROW>
    end
end
if isfield(cfg,'montageAuditDir')
    suffix='POSTCUE';if contextOnly,suffix='CONTEXT';end
    R04_table(rows,{'Subject','Session','ChannelIndex','OriginalHeaderLabel','ExpectedAnatomicalLabel','VerificationStatus','Common7'},fullfile(cfg.montageAuditDir,['IV2A_MONTAGE_' suffix '.csv']));
end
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
        if ~(isfield(cfg,'contextOnly')&&cfg.contextOnly)
            assert(numel(labels)>=4 && numel(unique(labels))==2,...
                'Run %d contains too few clean trials or an empty class.',runID);
        end
        runs(ri)=struct('X',Xi,'y',labels,'Run',runID,...
            'OriginalTrial',origIDs,'GlobalTrial',globIDs);
    end
end

function [X,y,trialInfo]=combineSelectedRuns(runs,runIDs)
    assert(~isempty(runIDs),'Empty run-ID list.');
    assert(all(ismember(runIDs,0:3)),'Invalid run-ID.');
    X=runs(runIDs(1)+1).X; X=X([],:,:); % retain dimensions even if no context survives
    y=[]; run=[]; originalTrial=[]; globalTrial=[];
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
fprintf('BioSig sload ready: %s\n',which('sload'));
fprintf('BioSig rs ready: %s\n',which('rs'));
end

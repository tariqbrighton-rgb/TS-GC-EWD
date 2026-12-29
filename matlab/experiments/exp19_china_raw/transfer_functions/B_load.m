function [X,y,fs,trialinfo]=B_load(cfg,ds,sid)
switch ds
    case 'IVa'
        file=fullfile(cfg.paths.IVa,['data_set_IVa_' sid '.mat']);assert(isfile(file),'Missing %s',file);
        S=load(file);assert(isfield(S,'cnt')&&isfield(S,'mrk')&&isfield(S,'nfo'),'Invalid IVa format');
        fs=double(S.nfo.fs);Xall=double(S.cnt)*0.1;
        labels=B_normalizeLabels(S.nfo.clab); ix=B_findCommon(labels,cfg.commonChannels,['IVa ' sid]);
        pos=double(S.mrk.pos(:));yy=double(S.mrk.y(:));
        assert(numel(pos)==numel(yy),'IVa marker count mismatch');
        valid=isfinite(yy);classes=sort(unique(yy(valid)));assert(numel(classes)==2,'Expected two IVa classes');
        inds=find(valid); nT=round(diff(cfg.epochSec)*fs); X=zeros(numel(inds),numel(ix),nT);good=false(numel(inds),1);
        for j=1:numel(inds)
            t=inds(j); first=pos(t)+round(cfg.epochSec(1)*fs);
            ii=first+(0:nT-1);
            if min(ii)<1 || max(ii)>size(Xall,1),continue;end
            Xi=Xall(ii,ix)';
            if all(isfinite(Xi(:))),X(j,:,:)=Xi;good(j)=true;end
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
        mask=ismember(yy,[1 2]);orig=find(mask);X=xx(mask,ix,goodT);y=yy(mask);
        assert(all(isfinite(X(:))),'Nonfinite samples in selected Chinese epochs; investigate QC provenance');
        trialinfo=table(repmat(string(sid),numel(y),1),orig,y,...
            'VariableNames',{'Subject','TrialID','OriginalLabel'});
    case 'IV2a'
        lc=cfg;lc.dataDir=cfg.paths.IV2a;lc.labelDir=cfg.paths.IV2aLabels;lc.nEEG=22;lc.fsExpected=250;
        [Xt,yt,Xe,ye,testIDs,record,fs]=loadIV2aBinary(sid,lc);
        X=cat(1,Xt(:,cfg.commonIndexIV2a,:),Xe(:,cfg.commonIndexIV2a,:));
        y=[yt;ye];
        trialinfo=table(repmat(string(sid),numel(y),1),...
            [repmat("T",numel(yt),1);repmat("E",numel(ye),1)],...
            [record.TrainOriginalIDs(:);testIDs(:)],y,...
            'VariableNames',{'Subject','Session','TrialID','OriginalLabel'});
    case 'Netherlands'
        lc=cfg;lc.dataDir=cfg.paths.Netherlands;lc.fsExpected=250;lc.nEEG=16;
        [runs,~]=loadNetherlandsSubject(str2double(sid),lc);
        [X,y,idx]=combineSelectedRuns(runs,0:3);
        X=X(:,cfg.commonIndexNL,:);fs=250;
        trialinfo=table(repmat(string(sid),numel(y),1),idx.Run,idx.OriginalTrial,idx.GlobalTrial,y,...
            'VariableNames',{'Subject','Run','OriginalTrial','GlobalTrial','OriginalLabel'});
    otherwise,error('Unsupported dataset');
end
assert(size(X,1)==numel(y),'EEG label count mismatch');
assert(size(X,2)==numel(cfg.commonChannels),'Harmonised electrodes mismatch');
assert(numel(unique(y))==2 && all(ismember(y,[1 2])),'Binary labels must be 1,2');
end

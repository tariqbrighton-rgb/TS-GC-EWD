function E20_raw(dataDir,outDir,w,W,coreDir)
% Experiment 20, raw Chinese recordings (XA resampled first, XB offset removed first): every fold is learned again with the published candidate scaling (minmax)
% and the corrected scaling (relative). Where the partition differs, both are decoded with the unchanged pipeline.
addpath(coreDir); cfg=EXPERIMENT_B_CONFIG(); L=dir(fullfile(dataDir,'S2*.mat')); L=L(~contains({L.name},'_')); vers={'XA','XB'}; rules={'minmax','relative'}; ks={cfg.K_signal_range,2}; names={'AutoK','FixedK2_Adaptive'};
for i0=1:2*numel(L), i=ceil(i0/2); ver=vers{2-mod(i0,2)};
 if mod(i0-1,W)~=w, continue, end
 id=[ver '_' L(i).name(1:end-4)]; of=fullfile(outDir,[id '.csv']); if isfile(of), continue, end
 D=load(fullfile(dataDir,L(i).name),ver,'y'); X=double(D.(ver)(:,:,1025:2560)); y=D.y; [X,y,~]=B_commonPreprocess(X,y,512,table((1:numel(y))'),cfg); A=H_makeAssignments(y,cfg); q=split(string(id),'_'); R=cell(0,14); tic
 for r=1:10, for k=1:5
  v=A(A.Repeat==r,:); s=zeros(numel(y),1); s(v.TrialIndex)=v.Fold; te=s==k; Xt=X(~te,:,:); Xe=X(te,:,:); yt=y(~te); ye=y(te); mo=learnTSGCEWDModel(Xt,cfg.fs,cfg);
  for m=1:2
   P=cell(1,2);
   for j=1:2, c=cfg; c.candidateScaling=rules{j}; c.K_signal_range=ks{m}; P{j}=part(mo,c); end
   same=isequal(P{1}.b,P{2}.b);
   for j=1:2
    ba=NaN; dr=[NaN NaN];
    if ~same
     [Ft,Fe]=trainExtractModeCSP(applyTSGCEWDFilterBank(Xt,cfg.fs,P{j}.b),yt,applyTSGCEWDFilterBank(Xe,cfg.fs,P{j}.b),struct('Ksignal',P{j}.K),cfg);
     yh=trainPredictLogisticTrainOnly(Ft,yt,Fe,cfg); ba=100*balancedAccuracy(ye,yh);
     if m==2, [~,~,at]=F_fitExplain(Ft,yt,Fe,cfg); dr=H_permuteBlocks(at,ye,cfg,'Chinese',char(q(2)),r,k); end
    end
    R(end+1,:)={q(1),q(2),names{m},rules{j},r,k,P{j}.K,double(P{j}.fb),P{j}.src,P{j}.b(2),string(sprintf('%.6f ',P{j}.b)),ba,dr(1),dr(2)}; %#ok<AGROW>
   end
  end
 end, end
 writetable(cell2table(R,'VariableNames',{'Dataset','Subject','Method','Rule','Repeat','Fold','K','Fallback','Source','B1','Boundaries','BA','Drop1','Drop2'}),of); fprintf('%s %.0f s\n',id,toc);
end
end
function p=part(mo,c)
[pk,K,s]=estimateKandPeaks_CSPMD(mo.fEvidence,mo.Q,mo.Pn,mo.Kn,mo.Sn,c); pk=sort(pk(:)'); b=zeros(1,K-1);
for i=1:K-1, b(i)=svmbBoundary(mo.fEvidence,mo.Q,mo.Pn,mo.Kn,mo.Sn,pk(i),pk(i+1),c); end
p=struct('K',K,'fb',s.fallbackUsed,'src',string(s.boundarySource),'b',enforceIncreasingBoundaries([0 b c.residualCutoffHz c.fs/2],c.fs));
end
function make_reference(coreDir,outFile)
% The MATLAB results for inputs.mat, written to reference.json. The Python and browser versions are compared with them.
here=fileparts(mfilename('fullpath')); if nargin<1, coreDir=fullfile(here,'..','matlab','core'); end
addpath(coreDir); I=load(fullfile(here,'inputs.mat')); cfg=EXPERIMENT_B_CONFIG(); cfg.candidateScaling='relative'; rules={'relative','minmax'}; L=struct([]); T=struct([]);
for i=1:size(I.P,1), X=reshape(I.P(i,:,:,:),size(I.P,2),7,300);
 for r=1:2, for mx=[10 2], c=cfg; c.candidateScaling=rules{r}; if mx==2, c.K_signal_range=2; end
  m=learnTSGCEWDModel(X,100,c); q=struct('case',i-1,'name',I.names{i},'scaling',rules{r},'maxModes',mx,'K',m.Ksignal,'fallback',logical(m.fallbackUsed),'source',char(m.boundarySource),'centres',{num2cell(m.peakAnchorsHz)},'boundaries',m.boundariesHz,'consensus',m.Q); L=[L q]; %#ok<AGROW>
 end, end
end
for n=I.ntrain(:)'
 a=1:n; b=41:70; c=cfg; m=learnTSGCEWDModel(I.D(a,:,:),100,c); y=I.y(:);
 [Ft,Fe]=trainExtractModeCSP(applyTSGCEWDFilterBank(I.D(a,:,:),100,m.boundariesHz),y(a),applyTSGCEWDFilterBank(I.D(b,:,:),100,m.boundariesHz),m,c);
 [yh,sc,raw,sel]=trainPredictLogisticTrainOnly(Ft,y(a),Fe,c); Z=(Ft-mean(Ft))./std(Ft); T=[T struct('ntrain',n,'K',m.Ksignal,'features',raw,'selected',sel,'keep',sort(rankFeaturesTstat(Z,y(a),c.maxSelectedFeatures))-1,'Ftrain1',Ft(1,:),'Ftest1',Fe(1,:),'predictions',yh','score',sc')]; %#ok<AGROW>
end
% a mode without any signal: its features are constant and must be left out
a=1:40; b=41:70; m=learnTSGCEWDModel(I.D(a,:,:),100,cfg); k=m.Ksignal; F=applyTSGCEWDFilterBank(I.D(a,:,:),100,m.boundariesHz); G=applyTSGCEWDFilterBank(I.D(b,:,:),100,m.boundariesHz);
F(:,:,:,k+1)=0; G(:,:,:,k+1)=0; m.Ksignal=k+1; [Ft,Fe]=trainExtractModeCSP(F,y(a),G,m,cfg); [yh,~,raw,sel]=trainPredictLogisticTrainOnly(Ft,y(a),Fe,cfg);
g=find(std(Ft)>1e-10); Z=(Ft(:,g)-mean(Ft(:,g)))./std(Ft(:,g)); C=struct('features',raw,'selected',sel,'keep',sort(g(rankFeaturesTstat(Z,y(a),cfg.maxSelectedFeatures)))-1,'predictions',yh');
if nargin<2, outFile=fullfile(here,'reference.json'); end
f=fopen(outFile,'w'); fprintf(f,'%s',jsonencode(struct('made_with',version,'learner',L,'decoder',T,'constant',C))); fclose(f); fprintf('%d learner cases, %d decoder cases\n',numel(L),numel(T));
end
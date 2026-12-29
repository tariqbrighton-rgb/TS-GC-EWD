function X19_eval(sid,ver,S,methods,tag)
% ver: 'XA' ResampleFirst, 'XB' OffsetFirst, 'CLEAN' provider-cleaned epochs (replay check)
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'..','..','core'),fullfile(here,'..','..','third_party'));of=fullfile(S,'out',sprintf('%s_%s_%s.csv',sid,ver,tag));if isfile(of),return;end
cfg=EXPERIMENT_B_CONFIG();cfg.EfixedK=2;cfg.EmemdDirections=64;cfg.EmvmdAlpha=2000;cfg.EmvmdTau=0;cfg.EmvmdDC=0;cfg.EmvmdInit=1;cfg.EmvmdTol=1e-7;cfg.EpeakSeparationHz=4;
if strcmp(ver,'CLEAN')
 h=fullfile(getenv('TSGCEWD_DATA'),'Chinese_Data');
 D=load(fullfile(h,[sid '_MI_left_right_clean.mat']));lab=B_normalizeLabels(D.chanlabels);ix=B_findCommon(lab,cfg.commonChannels,sid);xx=double(D.X);sz=size(xx);yy=double(D.y(:));
 if sz(1)==numel(yy)&&sz(3)==numel(lab),xx=permute(xx,[1 3 2]);elseif sz(3)==numel(yy)&&sz(1)==numel(lab),xx=permute(xx,[3 1 2]);elseif sz(2)==numel(yy)&&sz(1)==numel(lab),xx=permute(xx,[2 1 3]);end
 t=double(D.times_sec(:));g=find(t>=0.5-1e-8&t<3.5-1e-8);m=ismember(yy,[1 2]);X=xx(m,ix,g);y=yy(m);
else
 D=load(fullfile(S,'mat',[sid '.mat']),ver,'y');X=double(D.(ver)(:,:,1025:2560));y=D.y;
end
[X,y,~]=B_commonPreprocess(X,y,512,table((1:numel(y))'),cfg);N=numel(y);A=H_makeAssignments(y,cfg);
C=struct();dec=struct('MEMD',NaN,'MVMD',NaN);
for q={'MEMD','MVMD'}
 if ~ismember(q{1},methods),continue;end
 M=zeros(N,7,300,2);t0=tic;
 for i=1:N,if strcmp(q{1},'MEMD'),M(i,:,:,:)=E_memsTrial(squeeze(X(i,:,:)),cfg);else,M(i,:,:,:)=E_mvmdTrial(squeeze(X(i,:,:)),cfg);end,end
 C.(q{1})=double(single(M));dec.(q{1})=toc(t0);
end
R=cell(0,17);P=zeros(N,10,numel(methods));
for r=1:10
 v=A(A.Repeat==r,:);s=zeros(N,1);s(v.TrialIndex)=v.Fold;
 for k=1:5
  tr=find(s~=k);te=find(s==k);yt=y(tr);ye=y(te);Xt=X(tr,:,:);Xe=X(te,:,:);
  for j=1:numel(methods)
   me=methods{j};K=NaN;fb=NaN;b=[];m1=NaN;m2=NaN;d=[NaN NaN];src="";
   switch me
    case 'CSP',[Ft,Fe]=runBandCSP(Xt,Xe,yt,cfg.fs,cfg.standardCSPBandHz,cfg);
    case 'FBCSP',[Ft,Fe]=runBandCSP(Xt,Xe,yt,cfg.fs,cfg.fbcspBandsHz,cfg);
    case {'MEMD','MVMD'},K=2;[Ft,Fe,~]=trainExtractModeCSP(C.(me)(tr,:,:,:),yt,C.(me)(te,:,:,:),struct('Ksignal',2),cfg);
    otherwise
     lc=cfg;K=2;
     switch me
      case {'AutoK','FixedK2_Adaptive'},if strcmp(me,'FixedK2_Adaptive'),lc.K_signal_range=2;end;mo=learnTSGCEWDModel(Xt,cfg.fs,lc);b=mo.boundariesHz;K=mo.Ksignal;fb=double(mo.fallbackUsed);src=string(mo.boundarySource);
      case 'Fixed13',b=[0 13 40 50];
      case 'Fixed18',b=[0 18 40 50];
      case 'PSD_K2',[b,fb]=C_psdQuantileBoundaries(Xt,cfg.fs,2,cfg);
      case 'MEWT',[b,fb,~]=E_mewtMeanSpectrumBoundaries(Xt,cfg);
     end
     [Ft,Fe,~]=trainExtractModeCSP(applyTSGCEWDFilterBank(Xt,cfg.fs,b),yt,applyTSGCEWDFilterBank(Xe,cfg.fs,b),struct('Ksignal',K),cfg);
   end
   [yh,~,~,~,~]=trainPredictLogisticTrainOnly(Ft,yt,Fe,cfg);P(te,r,j)=yh;
   if ismember(me,{'FixedK2_Adaptive','Fixed13'})
    [y0,~,at]=F_fitExplain(Ft,yt,Fe,cfg);assert(isequal(y0,yh));y1=F_fitExplain(Ft(:,1:4),yt,Fe(:,1:4),cfg);y2=F_fitExplain(Ft(:,5:8),yt,Fe(:,5:8),cfg);
    m1=100*balancedAccuracy(ye,y1);m2=100*balancedAccuracy(ye,y2);d=H_permuteBlocks(at,ye,cfg,'Chinese',sid,r,k);
   end
   b1=NaN;if ~isempty(b),b1=b(2);end
   R(end+1,:)={sid,ver,me,r,k,numel(tr),numel(te),100*balancedAccuracy(ye,yh),K,fb,b1,string(sprintf('%.6f ',b)),src,m1,m2,d(1),d(2)}; %#ok<AGROW>
  end
 end
end
T=cell2table(R,'VariableNames',{'Subject','Version','Method','Repeat','Fold','NTrain','NTest','BA','K','Fallback','B1','Boundaries','Source','Mode1BA','Mode2BA','DropMode1','DropMode2'});
T.DecompositionSeconds=nan(height(T),1);for q={'MEMD','MVMD'},T.DecompositionSeconds(strcmp(T.Method,q{1}))=dec.(q{1});end
save(strrep(of,'.csv','.mat'),'P','y','methods','A');fid=fopen(of,'w');fclose(fid);writetable(T,of);
end
function X19_phys(sid,ver,S)
% spectra (IRASA), mu-peak capture and preservation of lateralisation; repeat 1, five held-out folds (as Experiments 11/13 extension)
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'..','..','core'),fullfile(here,'..','..','third_party'));of=fullfile(S,'out',sprintf('phys_%s_%s.csv',sid,ver));if isfile(of),return;end
cfg=EXPERIMENT_B_CONFIG();cfg.EfixedK=2;cfg.EpeakSeparationHz=4;D=load(fullfile(S,'mat',[sid '.mat']),ver,'y');Z=double(D.(ver));y=D.y;N=numel(y);T=table((1:N)');
[f,P,FR]=R04_irasa(Z(:,:,1025:2560),512);mt=R04_meanSpectrum(P,1:N,[3 5]);ma=R04_meanSpectrum(FR,1:N,[3 5]);SP=table(f(:),mt(:),ma(:),'VariableNames',{'Hz','Total','Aperiodic'});
[X,~,~]=B_commonPreprocess(Z(:,:,1025:2560),y,512,T,cfg);cc=cfg;cc.epochSec=[-1.5 3.5];Xc=Z(:,:,1:2560);[Y,~,~]=B_commonPreprocess(Xc,y,512,T,cc);
A=H_makeAssignments(y,cfg);v=A(A.Repeat==1,:);s=zeros(N,1);s(v.TrialIndex)=v.Fold;bands=[8 13;13 30];bn={'Mu','Beta'};
t=-1.5+(0:499)/100;mb=t>=-.75-1e-8&t<-.25-1e-8;mk=t>=.5-1e-8&t<2.5-1e-8;tn=-1.5+(0:2559)/512;nb=tn>=-.75&tn<-.25;nk=tn>=.5&tn<2.5;
rd=cell(1,2);nd=cell(1,2);for ib=1:2,[b,p]=R04_windowPower(Y,100,bands(ib,:),mb,mk);rd{ib}=R04_db(b,p);[b,p]=R04_windowPower(Xc,512,bands(ib,:),nb,nk);nd{ib}=R04_db(b,p);end
R=cell(0,12);M=cell(0,12);pol={'Adaptive','Fixed13','Fixed18','PSD_K2','MEWT'};
for k=1:5
 tr=find(s~=k);te=find(s==k);pt=R04_meanSpectrum(P,tr,[3 5]);at=R04_meanSpectrum(FR,tr,[3 5]);pe=R04_meanSpectrum(P,te,[3 5]);ae=R04_meanSpectrum(FR,te,[3 5]);
 dt=10*log10(pt./at);de=10*log10(pe./ae);lc=cfg;lc.K_signal_range=2;mo=learnTSGCEWDModel(X(tr,:,:),100,lc);
 B={mo.boundariesHz,[0 13 40 50],[0 18 40 50],C_psdQuantileBoundaries(X(tr,:,:),100,2,cfg),E_mewtMeanSpectrumBoundaries(X(tr,:,:),cfg)};
 for j=1:numel(pol)
  H2=buildTightFilters(f,B{j},100,1.5).^2;W=applyTSGCEWDFilterBank(Y(te,:,:),100,B{j});
  for ib=1:2
   w=R04_weights(H2,pt,R04_bandMask(f,bands(ib,:),ib));[~,sel]=max(w(1:2));[b,p]=R04_windowPower(W(:,:,:,sel),100,bands(ib,:),mb,mk);db=R04_db(b,p);
   for i=1:numel(te),c=te(i);R(end+1,:)={sid,ver,k,c,y(c),bn{ib},pol{j},sel,rd{ib}(c,3)-rd{ib}(c,5),nd{ib}(c,3)-nd{ib}(c,5),db(i,3)-db(i,5),nd{ib}(c,3)};end %#ok<AGROW>
   pk=R04_peak(f,dt,bands(ib,:),ib,2);[pq,pqd]=R04_peak(f,de,bands(ib,:),ib,2);cap=NaN;
   if isfinite(pk)&&isfinite(pq),a=R04_weights(H2,max(pt-at,0),abs(f-pk)<=1);e=R04_weights(H2,max(pe-ae,0),abs(f-pq)<=1);if all(isfinite(a))&&all(isfinite(e)),[~,g]=max(a(1:2));cap=e(g);end,end
   an=NaN;fb=NaN;if j==1,fb=double(mo.fallbackUsed);an=interp1(f,de,24);end
   M(end+1,:)={sid,ver,k,bn{ib},pol{j},B{j}(2),pk,pq,pqd,cap,fb,an}; %#ok<AGROW>
  end
 end
end
W=cell2table(R,'VariableNames',{'Subject','Version','Fold','Trial','Label','Band','Policy','Mode','Raw100','Native','ModeContrast','NativeC3'});
Q=cell2table(M,'VariableNames',{'Subject','Version','Fold','Band','Policy','B1','TrainPeakHz','TestPeakHz','TestPeakDB','PeakCapture','Fallback','Excess24'});
writetable(SP,strrep(of,'phys_','spec_'));writetable(Q,strrep(of,'phys_','part_'));writetable(W,of);
end
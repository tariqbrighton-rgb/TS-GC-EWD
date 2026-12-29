function G_plotSubject(evidence,pt,bands,ds,sid,file)
% Publication-safe diagnostic: actual class-conditional sensor powers,
% no uniform-pattern pseudo-scalp circles and no source-localisation claim.
try
  e=evidence{1,1};
  hf=figure('Visible','off','Color','w','Position',[50 50 1250 830]);
  subplot(2,2,1);hold on;
  plot(e.fHz,e.Power,'LineWidth',1.4);
  plot(e.fHz,e.Concentration,'LineWidth',1.3);
  plot(e.fHz,e.Stability,'LineWidth',1.3);
  plot(e.fHz,e.Consensus,'k','LineWidth',1.6);
  xline(e.BoundariesHz(2),'--k','Fold boundary');
  xlim([4 40]);grid on;
  xlabel('Frequency (Hz)');ylabel('Training-only spectral score');
  title('Spectral evidence and learned partition');
  legend({'Power','Concentration','Stability','Consensus'},'Location','best');
  subplot(2,2,2);
  sl=bands(bands.Repeat==1 & bands.Fold==1,:);
  mu=sl(strcmp(string(sl.Band),'mu_8_13_Hz'),:);
  beta=sl(strcmp(string(sl.Band),'beta_13_30_Hz'),:);
  order={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
  m=zeros(7,2);
  for j=1:7
      ix=strcmp(string(mu.Electrode),order{j});m(j,1)=mu.Class2MinusClass1_dB(ix);
      ix=strcmp(string(beta.Electrode),order{j});m(j,2)=beta.Class2MinusClass1_dB(ix);
  end
  bar(m);yline(0,'k-');
  set(gca,'XTick',1:7,'XTickLabel',order);grid on;
  ylabel('Class 2 / Class 1 post-cue power (dB)');
  title('Measured seven-sensor contrast (training only)');
  legend({'Mu 8-13 Hz','Beta 13-30 Hz'},'Location','best');
  subplot(2,2,3);a=pt(pt.Repeat==1 & pt.Fold==1,:);
  plot(a.TrialIndex,a.Mode1Logit,'o','MarkerSize',5);hold on;
  plot(a.TrialIndex,a.Mode2Logit,'x','MarkerSize',5);grid on;
  xlabel('Held-out trial index');ylabel('Exact additive logit');
  legend({'Mode 1','Mode 2'},'Location','best');
  title('Held-out decision contributions');
  subplot(2,2,4);
  scatter(a.Mode1Logit,a.Mode2Logit,35,a.Correct,'filled');grid on;
  xlabel('Mode 1 exact logit');ylabel('Mode 2 exact logit');
  title('Two-mode evidence vs correctness');
  sgtitle(sprintf('Experiment G | %s %s | repeat 1 fold 1',ds,sid),'Interpreter','none');
  exportgraphics(hf,file,'Resolution',200);close(hf);
catch ME
  if exist('hf','var') && ishghandle(hf),close(hf);end
  warning('G subject plot failed for %s %s: %s',ds,sid,ME.message);
end
end
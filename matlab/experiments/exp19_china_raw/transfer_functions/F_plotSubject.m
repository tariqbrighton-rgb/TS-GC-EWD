function F_plotSubject(evidence,sp,pt,ds,sid,file)
try
  e=evidence{1,1};
  hf=figure('Visible','off','Color','w','Position',[50,50,1250,750]);
  subplot(2,2,1);hold on;
  plot(e.fHz,e.Power,'LineWidth',1.4);plot(e.fHz,e.Concentration,'LineWidth',1.3);
  plot(e.fHz,e.Stability,'LineWidth',1.3);plot(e.fHz,e.Consensus,'k','LineWidth',1.8);
  xline(e.BoundariesHz(2),'--k','Mode boundary');
  xlabel('Frequency (Hz)');ylabel('Normalised evidence');xlim([4 40]);ylim([0 1.12]);
  legend({'Power','Concentration','Stability','Consensus'},'Location','best');grid on;
  title('Training-fold spectral evidence (R1, F1)');
  subplot(2,2,2);hold on;
  channels={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
  x=[-0.32 0.32 -0.56 0 0.56 -0.34 0.34];
  y=[0.48 0.48 0.08 0.08 0.08 -0.40 -0.40];
  th=linspace(0,2*pi,200);plot(cos(th),sin(th),'k-','LineWidth',1.3);
  plot([-0.12 0 0.12],[0.99 1.12 0.99],'k','LineWidth',1.2);
  for mk=1:2
      slice=sp(sp.Repeat==1 & sp.Fold==1 & sp.Mode==mk,:);
      mag=zeros(1,7);
      for c=1:7
          ix=strcmp(string(slice.Electrode),channels{c});
          mag(c)=mean(slice.AbsoluteScaledCSPActivation(ix));
      end
      for c=1:7
          scatter(x(c)+(mk-1)*0.025,y(c)-(mk-1)*0.025,30+330*mag(c),...
              'filled','MarkerEdgeColor','k','MarkerFaceColor',...
              [double(mk==2),0.30,double(mk==1)]);
      end
  end
  for c=1:7,text(x(c)+0.03,y(c)+0.05,channels{c},'FontSize',8);end
  axis equal;axis([-1.2 1.2 -1.1 1.3]);axis off;
  title('Seven-sensor CSP pattern magnitudes, schematic');
  subplot(2,2,3); p=pt(pt.Repeat==1 & pt.Fold==1,:);
  plot(p.TrialIndex,p.Mode1Logit,'o','MarkerSize',4);hold on;
  plot(p.TrialIndex,p.Mode2Logit,'x','MarkerSize',4);
  xlabel('Held-out trial index');ylabel('Logit contribution');legend('Mode 1','Mode 2');
  grid on;title('Exact classifier contributions');
  subplot(2,2,4); p=pt(pt.Repeat==1 & pt.Fold==1,:);
  scatter(p.Mode1Logit,p.Mode2Logit,26,p.Correct,'filled');xlabel('Mode 1 logit');ylabel('Mode 2 logit');
  title('Decision evidence vs correctness');grid on;
  sgtitle(sprintf('TS-GC-EWD Experiment F | %s %s',ds,sid),'Interpreter','none');
  exportgraphics(hf,file,'Resolution',200);close(hf);
catch ME
    if exist('hf','var') && ishghandle(hf),close(hf);end
    warning('F: optional plot failed for %s %s: %s',ds,sid,ME.message);
end
end

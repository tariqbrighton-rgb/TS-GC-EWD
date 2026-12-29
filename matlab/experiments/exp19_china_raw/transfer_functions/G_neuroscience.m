function [bandRows,sensorRows]=G_neuroscience(Xtrain,ytrain,modesTrain,ds,sid,r,k,cfg)
% Sensor-level DESCRIPTIVE class contrast, training folds ONLY.
% Not baseline-reference ERD/ERS and not cortical-source localisation.
ch=cfg.commonChannels;
bands=[8 13;13 30];names={'mu_8_13_Hz','beta_13_30_Hz'};
bp=G_bandPower(Xtrain,cfg.fs,bands);
bandRows=cell(14,10);h=0;
for ib=1:2
  for elec=1:7
    h=h+1;
    c1=mean(bp(ytrain==1,elec,ib));c2=mean(bp(ytrain==2,elec,ib));
    bandRows(h,:)={ds,sid,r,k,ch{elec},names{ib},c1,c2,10*log10((c2+eps)/(c1+eps)),numel(ytrain)};
  end
end
sensorRows=cell(14,10);h=0;
for mk=1:2
    M=squeeze(modesTrain(:,:,:,mk));
    for elec=1:7
       h=h+1;
       x1=squeeze(M(ytrain==1,elec,:));x2=squeeze(M(ytrain==2,elec,:));
       c1=mean(x1(:).^2);c2=mean(x2(:).^2);
       sensorRows(h,:)={ds,sid,r,k,mk,ch{elec},c1,c2,10*log10((c2+eps)/(c1+eps)),numel(ytrain)};
    end
end
end

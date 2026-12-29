function X19_transfer(S)
% Experiment 18 code; replay with the stored Chinese data first, then the reprocessed Chinese data (28 and 25 participants)
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'transfer_functions'));cfg=EXPERIMENT_B_CONFIG();cfg.EfixedK=2;
b=getenv('TSGCEWD_DATA');h=b;
cfg.paths.Chinese=fullfile(h,'Chinese_Data');cfg.paths.IV2a=fullfile(h,'IV2a_Data','EEG_BCI_IV_2a');cfg.paths.IV2aLabels=fullfile(h,'IV2a_Data','true_labels');cfg.paths.Netherlands=fullfile(h,'Netherlands_Data');cfg.paths.BioSig=fullfile(b,'biosig-3.9.8-Windows-64bit','biosig-3.9.8-Windows-64bit');
evalc('B_setupBioSig(cfg)');cfg.K_signal_range=2;cfg.numRepeats=1;cfg.useFeatureSelection=true;
cf=fullfile(S,'mat','cohorts.mat');
if isfile(cf),load(cf,'D');else
 aus=arrayfun(@(x)sprintf('A%02d',x),1:9,'UniformOutput',false);nl=arrayfun(@num2str,1:55,'UniformOutput',false);D=struct();
 D.IV2a=ld(cfg,'IV2a',aus);fprintf('IV2a loaded\n');D.Netherlands=ld(cfg,'Netherlands',nl);fprintf('NL loaded\n');D.Chinese=ld(cfg,'Chinese',M_chineseIDs(cfg));fprintf('CN loaded\n');save(cf,'D','-v7.3');
end
ids=arrayfun(@(z)sprintf('S%d',z),[201:206,208:217,219:230],'UniformOutput',false);C=ids(1:0);
for v={'XA','XB'}
 q=struct('X',{},'y',{},'id',{});for i=1:28,E=load(fullfile(S,'mat',[ids{i} '.mat']),v{1},'y');X=double(E.(v{1})(:,:,1025:2560));[X,y,~]=B_commonPreprocess(X,E.y,512,table((1:numel(E.y))'),cfg);q(i)=struct('X',X,'y',y,'id',ids{i});end
 D.(v{1})=q;D.([v{1} '25'])=q(~ismember(ids,{'S216','S229','S230'}));
end
R=cell(0,10);M=cell(0,6);nm={'Adaptive','Fixed13','Fixed18','CSP_8_30'};
for ch={'Chinese','XB','XA','XB25','XA25'}
 for pr={{ch{1},'IV2a'},{'IV2a',ch{1}},{ch{1},'Netherlands'},{'Netherlands',ch{1}}}
  a=D.(pr{1}{1});t=D.(pr{1}{2});X=cat(1,a.X);y=cat(1,a.y);
  for k=1:4
   m=M_fitSource(X,y,cfg,nm{k});M(end+1,:)={ch{1},pr{1}{1},pr{1}{2},nm{k},m.BoundaryHz,m.Fallback}; %#ok<AGROW>
   for j=1:numel(t),[p,~]=M_predict(m,t(j).X,cfg);yy=t(j).y;R(end+1,:)={ch{1},pr{1}{1},pr{1}{2},nm{k},t(j).id,numel(yy),100*balancedAccuracy(yy,p),100*B_macroF1(yy,p),numel(unique(p)),m.BoundaryHz};end %#ok<AGROW>
  end
 end
 fprintf('%s done\n',ch{1});
end
writetable(cell2table(R,'VariableNames',{'ChinaVersion','Source','Target','Method','Subject','N','BA','F1','NClasses','B1'}),fullfile(S,'out','transfer.csv'));
writetable(cell2table(M,'VariableNames',{'ChinaVersion','Source','Target','Method','B1','Fallback'}),fullfile(S,'out','transfer_models.csv'));
end
function q=ld(cfg,ds,ids)
q=struct('X',{},'y',{},'id',{});for i=1:numel(ids),[~,X,y]=evalc2(cfg,ds,ids{i});q(i)=struct('X',X,'y',double(y(:)),'id',ids{i});end
end
function [t,X,y]=evalc2(cfg,ds,id)
X=[];y=[];t=evalc('[X,y,fs,T]=B_load(cfg,ds,id);[X,y,T]=B_commonPreprocess(X,y,fs,T,cfg);');
end
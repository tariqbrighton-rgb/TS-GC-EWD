function X19_prep(sid,S)
% Raw MI sessions -> two versions differing only in the order of high-pass and resampling.
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'..','..','core'),fullfile(here,'..','..','third_party'));out=fullfile(S,'mat',[sid '.mat']);if isfile(out),fprintf('%s exists\n',sid);return;end
t0=tic;cfg=EXPERIMENT_B_CONFIG();common=cfg.commonChannels;pub=fullfile(S,'raw');
d=dir(fullfile(pub,[sid '_MI*.set']));n=numel(d);assert(n>=3,'Too few MI sessions %s',sid);
p=64;q=125;nyq=1/125;h=p*fir1(4004,0.9*nyq,kaiser(4005,5)); % EEGLAB pop_resample filter
XA=[];XB=[];y=[];ses=[];evi=[];DC=[];qc=cell(0,9);A59=[];
for j=1:n
 f=fullfile(pub,d(j).name);k=sscanf(d(j).name(numel(sid)+4:end),'%d');E=load(f,'-mat');if isfield(E,'EEG'),E=E.EEG;end
 assert(E.srate==1000&&E.trials==1,'Not a continuous 1000-Hz file');lab=B_normalizeLabels({E.chanlocs.labels});nc=double(E.nbchan);np=double(E.pnts);
 fid=fopen(strrep(f,'.set','.fdt'),'r','ieee-le');x=fread(fid,[nc np],'single=>double');fclose(fid);assert(isequal(size(x),[nc np])&&all(isfinite(x(:))));
 if j==1,lab0=lab;assert(nc==59,'Channels %d',nc);else,assert(isequal(lab,lab0),'Montage changed');end
 ty=str2double(string({E.event.type}))';la=double([E.event.latency])';dcm=mean(x,2);
 % quality on 1-40 Hz
 [b1,a1]=butter(2,[1 40]/500,'bandpass');z=filtfilt(b1,a1,(x-dcm)');ls=log(std(z)+eps);md=median(ls);bad=abs(ls-md)>5*1.4826*median(abs(ls-md));clear z
 [bh1,ah1]=butter(2,0.5/500,'high');[bh2,ah2]=butter(2,0.5/256,'high');
 a=rs(x',p,q,h);a=filtfilt(bh2,ah2,a-mean(a));
 b=filtfilt(bh1,ah1,x'-dcm');b=rs(b,p,q,h);
 a=a-mean(a(:,~bad),2);b=b-mean(b(:,~bad),2);
 ix=B_findCommon(lab,common,[sid ' MI' num2str(k)]);
 use=find(ismember(ty,[1 2]));kept=0;
 for e=use'
  c=round((la(e)-1)*p/q)+1;ii=c-768:c+2047;c1=round(la(e));
  if ii(1)<1||ii(end)>size(a,1),continue;end
  kept=kept+1;XA(end+1,:,:)=single(a(ii,ix)');XB(end+1,:,:)=single(b(ii,ix)');A59(end+1,:,:)=single(a(c:c+2047,:)'); %#ok<AGROW>
  y(end+1,1)=ty(e);ses(end+1,1)=k;evi(end+1,1)=e;DC(end+1,:)=mean(x(:,c1:min(c1+3999,np)),2)'; %#ok<AGROW>
 end
 qc(end+1,:)={sid,k,np/1000,nnz(ty==1),nnz(ty==2),nnz(ty==3),kept,nnz(bad),strjoin(lab(bad),' ')}; %#ok<AGROW>
end
QC=cell2table(qc,'VariableNames',{'Subject','Session','Seconds','Left','Right','Both','Kept','BadChannels','BadNames'});
labels=lab0;ix7=ix;save(out,'XA','XB','y','ses','evi','DC','labels','ix7','QC','-v7');save(strrep(out,'.mat','_A59.mat'),'A59','-v7');
fprintf('%s %d sessions, %d trials (%d/%d), median |DC| %.0f uV, bad ch %d, %.0f s\n',sid,n,numel(y),nnz(y==1),nnz(y==2),median(abs(DC(:))),sum(QC.BadChannels),toc(t0));
end
function y=rs(x,p,q,h)
m=numel(h)-1;np=ceil((m/2)/q)*q;y=resample([repmat(x(1,:),np,1);x;repmat(x(end,:),np,1)],p,q,h);k=np*p/q;y=y(k+1:end-k,:);
end
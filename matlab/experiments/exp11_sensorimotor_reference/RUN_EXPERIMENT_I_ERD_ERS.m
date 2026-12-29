function RUN_EXPERIMENT_I_ERD_ERS(dataFile,class1Name,class2Name,outputDir)
% Real baseline-normalised sensor-space ERD/ERS, where PRE-CUE samples exist.
% INPUT MAT fields: X [trials x channels x samples] (or known permutations),
% y labels {1,2}, fs, times_sec (cue is t=0), chanlabels.
% Labels must be verified from original dataset documentation and supplied.
% This analysis is descriptive; not a source-localisation or clinical test.
% Examples:
% RUN_EXPERIMENT_I_ERD_ERS('...\S201_MI_left_right_clean.mat',...
%     'LEFT imagery','RIGHT imagery')
if nargin<3 || isempty(class1Name)||isempty(class2Name)
    error('Supply dataset-verified class 1 AND class 2 names; do not infer them.');
end
assert(isfile(dataFile),'No MAT file found: %s',dataFile);
if nargin<4 || isempty(outputDir)
    [folder,stem]=fileparts(dataFile);
    outputDir=fullfile(folder,['I_ERD_ERS_' stem]);
end
S=load(dataFile);
required={'X','y','fs','times_sec','chanlabels'};
for j=1:numel(required)
    assert(isfield(S,required{j}),'Missing required %s; need original epoched pre-cue EEG',required{j});
end
fs=double(S.fs(1));t=double(S.times_sec(:));
y=double(S.y(:));assert(numel(unique(y))==2 && all(ismember(unique(y),[1 2])),...
    'Only verified two-class 1/2 label mapping supported');
labels=strtrim(string(S.chanlabels));labels=labels(:);
x=double(S.X);sz=size(x);nt=numel(y);nc=numel(labels);
if sz(1)==nt && sz(2)==nc
    X=x;
elseif sz(1)==nt && sz(3)==nc
    X=permute(x,[1 3 2]);
elseif sz(3)==nt && sz(1)==nc
    X=permute(x,[3 1 2]);
elseif sz(2)==nt && sz(1)==nc
    X=permute(x,[2 1 3]);
else
    error('Cannot identify trial/channel/time dimensions. Manually verify MAT geometry.');
end
assert(size(X,3)==numel(t),'Time axis does not match EEG samples');
assert(max(abs(diff(t)-1/fs))<2/fs,'times_sec not uniformly sampled at fs');
preWindow=[-0.75 -0.25];postWindow=[0.5 2.5];
assert(min(t)<=preWindow(1)+1/fs && max(t)>=postWindow(2)-1/fs,...
    ['No suitable PRE-CUE and post-cue time range. This is NOT an ERD/ERS dataset.' ...
    ' Obtain the original continuous recording or pre-cue epochs.']);
iBase=find(t>=preWindow(1)&t<preWindow(2));
iPost=find(t>=postWindow(1)&t<postWindow(2));
assert(numel(iBase)>=round(0.4*fs) && numel(iPost)>=round(1.9*fs),...
    'Insufficient samples in the prespecified analysis windows');
common={'FC1','FC2','C3','Cz','C4','CP1','CP2'};
[ok,ix]=ismember(upper(string(common)),upper(labels));
assert(all(ok),'Missing a required common sensor; check montage labels');
X=X(:,ix,:);
assert(all(isfinite(X(:))),'Nonfinite source EEG: verify upstream trial QC');
assert(fs>60,'Need fs >= 100 Hz to reliably assess beta up to 30 Hz');
bands=[8 13;13 30];bandNames={'mu_8_13','beta_13_30'};
rows=cell(numel(y)*numel(common)*2,9);jj=0;
P=zeros(numel(y),numel(common),2);
for ib=1:2
    [b,a]=butter(4,bands(ib,:)/(fs/2),'bandpass');
    % Full-epoch zero-phase filter: avoid edge-window filtering artefact.
    Y=zeros(size(X));
    for trial=1:numel(y)
        sig=squeeze(X(trial,:,:))';
        assert(size(sig,1)>3*max(numel(a),numel(b)),'Epoch too short for stable filtfilt');
        Y(trial,:,:)=filtfilt(b,a,sig)';
    end
    base=mean(Y(:,:,iBase).^2,3);
    post=mean(Y(:,:,iPost).^2,3);
    P(:,:,ib)=10*log10((post+eps)./(base+eps));
    for i=1:numel(y)
        for ch=1:numel(common)
            jj=jj+1;
            rows(jj,:)={string(dataFile),i,y(i),string(common{ch}),...
                string(bandNames{ib}),base(i,ch),post(i,ch),P(i,ch,ib),fs};
        end
    end
end
T=cell2table(rows,'VariableNames',{'SourceFile','TrialIndex','Class',...
    'Electrode','Band','BaselinePower','PostCuePower','ERD_ERS_dB','SamplingFrequency'});
if ~isfolder(outputDir),mkdir(outputDir);end
writetable(T,fullfile(outputDir,'I_TRIAL_ERD_ERS.csv'));
Srows=cell(28,6);k=0;
for ib=1:2
    for ch=1:7
        for cls=1:2
            v=squeeze(P(y==cls,ch,ib));k=k+1;
            Srows(k,:)={string(common{ch}),string(bandNames{ib}),cls,...
                I_className(cls,class1Name,class2Name),...
                mean(v),std(v)/sqrt(numel(v))};
        end
    end
end
U=cell2table(Srows,'VariableNames',{'Electrode','Band','Class',...
    'ClassName','MeanERD_ERS_dB','SEMAcrossTrials_dB'});
writetable(U,fullfile(outputDir,'I_CLASS_SENSOR_SUMMARY.csv'));
try
    fig=figure('Visible','off','Color','w','Position',[50 50 1100 670]);
    for ib=1:2
        subplot(2,1,ib);
        vals=zeros(7,2);
        for ch=1:7
            for cls=1:2,vals(ch,cls)=mean(P(y==cls,ch,ib));end
        end
        bar(vals);yline(0,'k--');grid on;
        set(gca,'XTick',1:7,'XTickLabel',common);
        ylabel('Post-cue vs pre-cue band power (dB)');
        legend({char(class1Name),char(class2Name)},'Location','best');
        title(sprintf('True baseline-normalised %s, sensor-space only',bandNames{ib}));
    end
    exportgraphics(fig,fullfile(outputDir,'I_ERD_ERS_SEVEN_SENSORS.png'),'Resolution',200);
    close(fig);
catch ME
    warning('Figure failed: %s',ME.message);
end
fprintf('Genuine baseline normalisation completed: %s\n',outputDir);
fprintf('NEGATIVE values = desynchronisation relative to PRE-CUE baseline.\n');
fprintf('Class differences are descriptive until participant-level group statistics.\n');
end

function name=I_className(cls,name1,name2)
if cls==1,name=string(name1);else,name=string(name2);end
end

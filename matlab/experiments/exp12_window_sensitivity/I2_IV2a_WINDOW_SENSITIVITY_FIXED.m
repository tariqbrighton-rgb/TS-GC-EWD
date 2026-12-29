function I2_IV2a_WINDOW_SENSITIVITY_FIXED()
% EXPERIMENT I2: physiological ERD/ERS window robustness, IV2a A01T--A09T.
% Uses ONLY saved, event-audited pre-cue-inclusive training-session epochs
% from I_IV2a_ALL9_BATCH.m. No new classification or TS-GC-EWD fit.
%
% Purpose: check whether the originally observed right-hand C3-vs-C4 beta
% lateralisation survives plausible a priori baseline/task windows.
% Negative contrast = lower baseline-normalised power contralaterally.
%
% Important: exploratory window sensitivity; all 3x3 comparisons are
% correlated, and are NOT nine independent replication experiments.
% Do not interpret these as independent-session, neural-source or
% TS-GC-EWD mode-specific validation.
%
% MATLAB R2025a / Signal Processing Toolbox; no Statistics Toolbox needed.
% FIXED 2026-10-14: consistent uppercase channel matching; load trial IDs.

clc;
homeDir=getenv('USERPROFILE');
assert(~isempty(homeDir),'USERPROFILE is empty; use Windows MATLAB.');
root=fullfile(homeDir,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
    'IV2a_ALL9_TRAINING_20261014');
assert(isfolder(root),'Missing completed nine-person Experiment I root:\n%s',root);
out=fullfile(homeDir,'TSGCEWD_RESULTS','EXPERIMENT_I_ERD_ERS', ...
    'I2_WINDOW_SENSITIVITY_20261014');
if ~isfolder(out), mkdir(out); end

% The third baseline and second task window reproduce the completed I1 run.
baseNames=["B1_early" "B2_middle" "B3_original"];
baseWins=[-1.25 -0.75; -1.00 -0.50; -0.75 -0.25];
postNames=["P1_early" "P2_original" "P3_late"];
postWins=[0.50 1.50; 0.50 2.50; 1.00 3.00];
bandNames=["mu_8_13" "beta_13_30"];
bandEdges=[8 13;13 30];
sensorNames=["FC1" "FC2" "C3" "Cz" "C4" "CP1" "CP2"];

subjRows=cell(9*2*3*3*2,12); nr=0;
qcRows=cell(9,5);
maxOriginalDifference=0;
referenceFile=fullfile(root,'I_ALL9_CLASS_SENSOR_SUMMARY.csv');
assert(isfile(referenceFile), ...
    'Original I_ALL9_CLASS_SENSOR_SUMMARY.csv is required for replication check.');
original=readtable(referenceFile,'TextType','string');

for sid=1:9
    subject=sprintf('A%02d',sid);
    fp=fullfile(root,subject,[subject 'T_LEFT_RIGHT_PRE_CUE.mat']);
    assert(isfile(fp),'Missing saved EEG epochs:\n%s',fp);
    s=load(fp,'X','y','fs','times_sec','chanlabels','originalTrialNumber');
    X=double(s.X); y=double(s.y(:)); fs=double(s.fs);
    t=double(s.times_sec(:));
    labels=upper(strtrim(string(s.chanlabels(:))));
    assert(ndims(X)==3 && size(X,1)==numel(y) && size(X,3)==numel(t), ...
        'Unexpected EEG dimensions for %s',subject);
    assert(abs(fs-250)<0.01 && all(ismember(unique(y),[1;2])), ...
        'Unexpected sampling rate or class coding for %s',subject);
    % Both arrays must use the SAME case (Cz -> CZ).
    expectedLabels=upper(strtrim(sensorNames));
    [found,idx]=ismember(expectedLabels,labels);
    if ~all(found)
        error('Channel mismatch for %s. Expected: %s. Found: %s', ...
            subject,strjoin(expectedLabels,', '),strjoin(labels.',', '));
    end
    X=X(:,idx,:);
    ixC3=find(sensorNames=="C3",1);
    ixC4=find(sensorNames=="C4",1);
    assert(all(isfinite(X(:))),'Nonfinite EEG in %s',subject);
    assert(numel(s.originalTrialNumber)==numel(y) && ...
        numel(unique(s.originalTrialNumber))==numel(y), ...
        'Original trial identities are missing or not unique for %s',subject);
    qcRows(sid,:)={string(subject),numel(y),sum(y==1),sum(y==2), ...
        numel(unique(s.originalTrialNumber))};

    fprintf('\n[%s] %d accepted left/right EEG trials\n',subject,numel(y));
    for bi=1:2
        [b,a]=butter(4,bandEdges(bi,:)/(fs/2),'bandpass');
        % Exact filtering strategy from RUN_EXPERIMENT_I_ERD_ERS.m.
        Y=zeros(size(X));
        for tr=1:numel(y)
            sig=squeeze(X(tr,:,:)).';   % [samples x channels]
            Y(tr,:,:)=filtfilt(b,a,sig).';
        end
        Y2=Y.^2;
        for ib=1:3
            baseIdx=(t>=baseWins(ib,1) & t<baseWins(ib,2));
            assert(nnz(baseIdx)>=100,'Baseline is too short');
            basePower=mean(Y2(:,:,baseIdx),3);
            for ip=1:3
                postIdx=(t>=postWins(ip,1) & t<postWins(ip,2));
                assert(nnz(postIdx)>=250,'Task window is too short');
                postPower=mean(Y2(:,:,postIdx),3);
                erd=10*log10((postPower+eps)./(basePower+eps));
                for cls=1:2
                    if cls==1
                        imagery="LeftHand"; cIdx=ixC4; iIdx=ixC3;
                    else
                        imagery="RightHand"; cIdx=ixC3; iIdx=ixC4;
                    end
                    keep=(y==cls);
                    contra=mean(erd(keep,cIdx));
                    ipsi=mean(erd(keep,iIdx));
                    delta=mean(erd(keep,cIdx)-erd(keep,iIdx));
                    nr=nr+1;
                    subjRows(nr,:)={string(subject),bandNames(bi),imagery, ...
                        baseNames(ib),baseWins(ib,1),baseWins(ib,2), ...
                        postNames(ip),postWins(ip,1),postWins(ip,2), ...
                        contra,ipsi,delta};
                end
                % Automatically verify numerical agreement with I1 original
                % for baseline B3 and task window P2, on C3 and C4.
                if ib==3 && ip==2
                    for cls=1:2
                        for sensor=["C3" "C4"]
                            thisChannel=find(sensorNames==sensor,1);
                            value=mean(erd(y==cls,thisChannel));
                            rec=original.Subject==string(subject) & ...
                                original.Band==bandNames(bi) & ...
                                original.Class==cls & ...
                                original.Electrode==sensor;
                            assert(sum(rec)==1,'Original I1 summary lookup failed');
                            diff=abs(value-original.MeanERD_ERS_dB(rec));
                            maxOriginalDifference=max(maxOriginalDifference,diff);
                        end
                    end
                end
            end
        end
    end
end
S=cell2table(subjRows(1:nr,:), 'VariableNames',{ ...
    'Subject','Band','Imagery','BaselineID','BaselineStartSec','BaselineEndSec', ...
    'PostID','PostStartSec','PostEndSec','ContraMean_dB','IpsiMean_dB', ...
    'ContraMinusIpsi_dB'});
assert(height(S)==324,'Expected 9 x 2 bands x 2 classes x 3 x 3 rows');
assert(maxOriginalDifference<1e-6, ...
    'Recalculation differs from previously saved Experiment I1 results');
writetable(S,fullfile(out,'I2_SUBJECT_WINDOW_LATERALITY.csv'));

cohort=cell(2*2*3*3,12); nc=0;
for bi=1:2
    for cls=1:2
        imagery=["LeftHand" "RightHand"];
        for ib=1:3
            for ip=1:3
                selected=S.Band==bandNames(bi) & ...
                    S.Imagery==imagery(cls) & ...
                    S.BaselineID==baseNames(ib) & ...
                    S.PostID==postNames(ip);
                Q=S(selected,:);
                assert(height(Q)==9 && numel(unique(Q.Subject))==9, ...
                    'Each comparison must have exactly nine participants');
                d=Q.ContraMinusIpsi_dB;
                mn=mean(d); sd=std(d);
                se=sd/sqrt(9);
                % Student t critical 2.3060 for df=8, two-sided 95%.
                halfwidth=2.306004135204166*se;
                nNegative=sum(d<0);
                nPositive=sum(d>0);
                nNonzero=nNegative+nPositive;
                if nNonzero>0
                    smallCount=min(nNegative,nPositive);
                    a=0;
                    for k=0:smallCount
                        a=a+nchoosek(nNonzero,k);
                    end
                    signP=min(1,2*a/2^nNonzero);
                else
                    signP=1;
                end
                nc=nc+1;
                cohort(nc,:)={bandNames(bi),imagery(cls),baseNames(ib), ...
                    postNames(ip),9,mn,mn-halfwidth,mn+halfwidth, ...
                    nNegative,nPositive,signP, ...
                    mean(Q.ContraMean_dB)};
            end
        end
    end
end
G=cell2table(cohort(1:nc,:), 'VariableNames',{ ...
    'Band','Imagery','BaselineID','PostID','NSubjects', ...
    'MeanContraMinusIpsi_dB','CI95_Low_dB','CI95_High_dB', ...
    'N_Negative','N_Positive','ExactTwoSidedSignP', ...
    'MeanContralateralERD_dB'});
writetable(G,fullfile(out,'I2_GROUP_WINDOW_SUMMARY.csv'));
Q=cell2table(qcRows,'VariableNames',{ ...
    'Subject','AcceptedTrials','LeftTrials','RightTrials','UniqueTrialIDs'});
writetable(Q,fullfile(out,'I2_METHOD_QC.csv'));

% Plots: mean right-hand lateralisation, shown for all nine preplanned
% time-window combinations; signs rather than significance stars.
for bi=1:2
    C=nan(3,3);N=zeros(3,3);
    for ib=1:3
        for ip=1:3
            rr=G.Band==bandNames(bi) & G.Imagery=="RightHand" & ...
                G.BaselineID==baseNames(ib) & G.PostID==postNames(ip);
            C(ib,ip)=G.MeanContraMinusIpsi_dB(rr);
            N(ib,ip)=G.N_Negative(rr);
        end
    end
    fig=figure('Visible','off','Color','w','Position',[50 60 940 565]);
    imagesc(C); colormap(parula(256)); colorbar;
    set(gca,'XTick',1:3,'XTickLabel',cellstr(postNames), ...
        'YTick',1:3,'YTickLabel',cellstr(baseNames),'FontSize',12);
    xlabel('Post-cue analysis window');ylabel('Pre-cue baseline window');
    title(sprintf('IV2a right-hand %s: contralateral C3 minus ipsilateral C4', ...
        char(bandNames(bi))),'Interpreter','none');
    for ib=1:3
        for ip=1:3
            text(ip,ib,sprintf('%+.3f dB\n%d/9 negative',C(ib,ip),N(ib,ip)), ...
                'HorizontalAlignment','center','FontWeight','bold', ...
                'Color','k','BackgroundColor',[1 1 1],'FontSize',11);
        end
    end
    fn=sprintf('I2_RIGHT_HAND_%s_WINDOW_HEATMAP.png',char(bandNames(bi)));
    exportgraphics(fig,fullfile(out,fn),'Resolution',230);close(fig);
end

fprintf('\n===== EXPERIMENT I2 WINDOW ROBUSTNESS COMPLETE =====\n');
fprintf('Subjects: 9; subject contrasts: %d; cohort comparisons: %d\n',height(S),height(G));
fprintf('Maximum original I1 difference: %.3g dB\n',maxOriginalDifference);
originalResult=G(G.Band=="beta_13_30" & G.Imagery=="RightHand" & ...
    G.BaselineID=="B3_original" & G.PostID=="P2_original",:);
disp(originalResult);
fprintf('All output files: %s\n',out);
fprintf(['Upload I2_SUBJECT_WINDOW_LATERALITY.csv and ', ...
    'I2_GROUP_WINDOW_SUMMARY.csv.\n']);
fprintf('CAUTION: window choices are correlated exploratory robustness checks.\n');
end

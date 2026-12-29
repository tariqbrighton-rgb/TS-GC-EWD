function J_EXPLANATION_STABILITY(rootDir)
% Stability of matched held-out TRIAL logit contributions over CV repeats.
% Requires FULL 10 x 5 runs. Correlation across actual participant trials,
% then mean/median over pairs of repeats; folds are NOT independent N.
if nargin<1||isempty(rootDir)
    cfg=EXPERIMENT_F_CONFIG();
    rootDir=fullfile(fileparts(cfg.FoutputRoot),'EXPERIMENT_H_BOUNDARY_CONTROL_V1');
end
F=dir(fullfile(rootDir,'H_*_FULL','*_H_predictions.csv'));
conds=["Adaptive","Fixed13","Fixed18"];
assert(~isempty(F),'Requires FULL H predictions; no pilot-only stability claims.');
output={};
for k=1:numel(F)
    P=readtable(fullfile(F(k).folder,F(k).name),'TextType','string');
    ds=P.Dataset(1);subject=P.Subject(1);
    conds=["Adaptive","Fixed13","Fixed18"];
    for ci=1:3
        X=P(P.Condition==conds(ci),:);
        repeats=unique(X.Repeat);
        if numel(repeats)<2,continue;end
        trialIDs=unique(X.TrialIndex);
        mat1=nan(numel(trialIDs),numel(repeats));
        mat2=mat1;matFull=mat1;
        for r=1:numel(repeats)
            Q=X(X.Repeat==repeats(r),:);
            [tf,ix]=ismember(trialIDs,Q.TrialIndex);
            assert(all(tf)&&numel(unique(Q.TrialIndex))==height(Q),...
                'Each original trial must appear EXACTLY once per repeat');
            mat1(:,r)=Q.Mode1Logit(ix);
            mat2(:,r)=Q.Mode2Logit(ix);
            matFull(:,r)=Q.TotalLogit(ix);
        end
        r1=[];r2=[];rf=[];
        for a=1:numel(repeats)
            for b=a+1:numel(repeats)
                r1(end+1)=J_pearson(mat1(:,a),mat1(:,b)); %#ok<AGROW>
                r2(end+1)=J_pearson(mat2(:,a),mat2(:,b)); %#ok<AGROW>
                rf(end+1)=J_pearson(matFull(:,a),matFull(:,b)); %#ok<AGROW>
            end
        end
        output(end+1,:)={ds,subject,conds(ci),numel(trialIDs),numel(repeats),...
            J_nanmedian(r1),J_nanmedian(r2),J_nanmedian(rf),...
            mean(isfinite(r1)),mean(isfinite(r2))}; %#ok<AGROW>
    end
    fprintf('Stability %s %s complete\n',ds,subject);
end
T=cell2table(output,'VariableNames',{'Dataset','Subject','Condition',...
    'NTrials','NRepeats','MedianPairCorrelationMode1',...
    'MedianPairCorrelationMode2','MedianPairCorrelationTotalLogit',...
    'FractionDefinedMode1','FractionDefinedMode2'});
writetable(T,fullfile(rootDir,'J_SUBJECT_STABILITY.csv'));
cohorts=unique(T.Dataset);S={};
for c=1:numel(cohorts)
    for j=1:3
        sel=T.Dataset==cohorts(c)&T.Condition==conds(j);
        Q=T(sel,:);
        if isempty(Q),continue;end
        S(end+1,:)={cohorts(c),conds(j),height(Q),...
            J_nanmedian(Q.MedianPairCorrelationMode1),...
            J_nanmedian(Q.MedianPairCorrelationMode2),...
            J_nanmedian(Q.MedianPairCorrelationTotalLogit)}; %#ok<AGROW>
    end
end
S=cell2table(S,'VariableNames',{'Dataset','Condition','NSubjects',...
    'MedianMode1Stability','MedianMode2Stability','MedianTotalLogitStability'});
writetable(S,fullfile(rootDir,'J_COHORT_STABILITY.csv'));disp(S);
fprintf('Repeat correlation measures fitted classifier reproducibility, NOT causal EEG mechanisms.\n');
end

function r=J_pearson(a,b)
a=a(:);b=b(:);good=isfinite(a)&isfinite(b);
a=a(good);b=b(good);r=nan;
if numel(a)<4||std(a)<1e-10||std(b)<1e-10,return;end
c=corrcoef(a,b);r=c(1,2);
end
function m=J_nanmedian(x)
x=x(isfinite(x));if isempty(x),m=nan;else,m=median(x);end
end

function SUMMARISE_EXPERIMENT_B()
% Cross-context summary for COMPLETED EXPERIMENT B ONLY.
% Independent uncertainty unit = PARTICIPANT, not fold or repeat.
% Never interpret differences as a causal effect of country/culture.
cfg=EXPERIMENT_B_CONFIG();
dsets={'IVa','Chinese','IV2a','Netherlands'};
expected=[5 25 9 55];
allSubjects=table(); datasetRows={}; pairedRows={};
methods={'CSP_8_30','FBCSP_9bands','TSGCEWD_FixedK2','TSGCEWD_AutoK'};
for di=1:numel(dsets)
    ds=dsets{di};folder=fullfile(cfg.outputRoot,['B_' ds '_FULL']);
    file=fullfile(folder,'ALL_SubjectSummary.csv');
    assert(isfile(file),'Complete FULL output missing for %s at %s',ds,file);
    T=readtable(file,'TextType','string');
    T.Subject=string(T.Subject); T.Method=string(T.Method);
    assert(numel(unique(T.Subject))==expected(di), ...
        'Expected %d unique participants for %s, got %d',expected(di),ds,numel(unique(T.Subject)));
    assert(height(T)==expected(di)*numel(methods),'Missing per-subject method results in %s',ds);
    T.Dataset=repmat(string(ds),height(T),1);
    allSubjects=[allSubjects;T]; %#ok<AGROW>
    for mi=1:numel(methods)
        m=methods{mi};S=T(T.Method==string(m),:);
        assert(height(S)==expected(di) && all(S.NFolds==50), ...
            'Incomplete full 10x5 CV for %s/%s',ds,m);
        val=S.MeanBalancedAccuracyPercent;
        sd=std(val,0);mu=mean(val);
        hw=tinv(.975,numel(val)-1)*sd/sqrt(numel(val));
        datasetRows(end+1,:)={ds,m,numel(val),mu,sd,mu-hw,mu+hw, ...
            mean(S.MeanAccuracyPercent),mean(S.MeanMacroF1Percent)}; %#ok<AGROW>
    end
    a=T(T.Method=="TSGCEWD_AutoK",:);
    for mi=1:3
        b=T(T.Method==string(methods{mi}),:);
        aa=sortrows(a,'Subject');bb=sortrows(b,'Subject');
        assert(isequal(string(aa.Subject),string(bb.Subject)), 'Paired subject IDs mismatch.');
        d=aa.MeanBalancedAccuracyPercent-bb.MeanBalancedAccuracyPercent;
        sd=std(d,0);mu=mean(d);hw=tinv(.975,numel(d)-1)*sd/sqrt(numel(d));
        pairedRows(end+1,:)={ds,['AutoK minus ' methods{mi}],numel(d),mu,sd,mu-hw,mu+hw}; %#ok<AGROW>
    end
end
D=cell2table(datasetRows,'VariableNames',{'Dataset','Method','NSubjects','MeanBA_percent',...
    'SD_AmongSubjects_pp','CI95_Lower_percent','CI95_Upper_percent',...
    'MeanAccuracy_percent','MeanMacroF1_percent'});
P=cell2table(pairedRows,'VariableNames',{'Dataset','Comparison','NSubjects',...
    'PairedMeanDiff_pp','SD_Differences_pp','CI95_Lower_pp','CI95_Upper_pp'});
if ~isfolder(cfg.outputRoot),mkdir(cfg.outputRoot);end
writetable(D,fullfile(cfg.outputRoot,'EXPERIMENT_B_ALL_DATASETS_METHOD_SUMMARY.csv'));
writetable(P,fullfile(cfg.outputRoot,'EXPERIMENT_B_WITHIN_DATASET_PAIRED_CONTRASTS.csv'));
writetable(allSubjects,fullfile(cfg.outputRoot,'EXPERIMENT_B_ALL_PARTICIPANT_SUMMARIES.csv'));
fprintf('Wrote harmonised descriptive comparison across 94 participants to %s\n',cfg.outputRoot);
fprintf(['Note: these participant-level t intervals are descriptive, especially for IVa n=5. ' ...
 'The four data sources differ by task, protocol, reference and recruitment.\n']);
end

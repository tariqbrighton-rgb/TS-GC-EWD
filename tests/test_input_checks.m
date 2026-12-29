function test_input_checks()
% Checks that the MATLAB learner and classifier stop with a clear message when the input cannot be used.
here=fileparts(mfilename('fullpath')); addpath(fullfile(here,'..','matlab','core')); I=load(fullfile(here,'inputs.mat')); cfg=EXPERIMENT_B_CONFIG();
X=reshape(I.P(2,:,:,:),size(I.P,2),7,300); N=X; N(1,1,5)=NaN; bad=0;
bad=bad+stops('missing values are refused','TSGCEWD:MissingValues',@()learnTSGCEWDModel(N,100,cfg));
bad=bad+stops('a sampling rate of 60 Hz is refused','TSGCEWD:SamplingRate',@()learnTSGCEWDModel(X,60,cfg));
bad=bad+stops('a sampling rate of 80 Hz is refused','TSGCEWD:SamplingRate',@()learnTSGCEWDModel(X,80,cfg));
bad=bad+stops('constant signals are refused','TSGCEWD:Constant',@()learnTSGCEWDModel(zeros(20,7,300),100,cfg));
bad=bad+stops('a single trial is refused','TSGCEWD:Trials',@()learnTSGCEWDModel(X(1,:,:),100,cfg));
y=I.y(1:40); F=ones(40,8); bad=bad+stops('features that do not vary are refused','',@()trainPredictLogisticTrainOnly(F,y,F,cfg));
for fs=[80.5 100 128 160 250 256 500 512 1000]
    m=learnTSGCEWDModel(X,fs,cfg); if any(diff(m.boundariesHz)<=0) || m.boundariesHz(end)>fs/2+1e-9, bad=bad+1; fprintf('FAIL boundaries at %g Hz\n',fs); end
end
fprintf('boundaries checked at nine sampling rates\n'); if bad, error('%d checks failed',bad); end
disp('ALL MATLAB INPUT CHECKS PASSED');
end
function n=stops(name,id,f)
n=1; try, f(); catch e, n=double(~isempty(id) && ~strcmp(e.identifier,id)); end
if n, fprintf('FAIL %s\n',name); else, fprintf('PASS %s\n',name); end
end

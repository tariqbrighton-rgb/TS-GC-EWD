% Set TSGCEWD_DATA (raw data), NN_OUT (output folder) and BENCH (matlab/experiments/exp07_benchmark), then call for each dataset:
%   export_benchmark([1 1 5]); export_benchmark([2 1 25]); export_benchmark([3 1 9]); export_benchmark([4 1 55])
function export_benchmark(part)
% Exports exactly the benchmark input (seven electrodes, 100 Hz, 4-40 Hz, 0.5-3.5 s) and its stored folds. Reads only.
h=getenv('TSGCEWD_DATA'); out=getenv('NN_OUT'); R=getenv('BENCH'); setenv('TSGCEWD_DATA',h); addpath(R); 
cfg=EXPERIMENT_B_CONFIG(); if ~isfile(fullfile(cfg.paths.IVa,'data_set_IVa_aa.mat')), cfg.paths.IVa=fullfile(h,'IVa_Data'); end
src=fileread(fullfile(R,'RUN_EXPERIMENT_E.m')); L=splitlines(string(src)); k=find(startsWith(L,'function '),2); d=tempname; mkdir(d);
f=fopen(fullfile(d,'bfun.m'),'w'); fprintf(f,'%s\n',"function varargout=bfun(n,varargin), [varargout{1:nargout}]=feval(n,varargin{:}); end",L(k(2):end)); fclose(f); addpath(d);
g={'IVa','Chinese','IV2a','Netherlands'}; ds=g{part(1)}; items=bfun('B_subjectList',cfg,ds,false); a=part(2); b=min(part(3),numel(items));
if strcmp(ds,'IV2a'), bfun('B_setupBioSig',cfg); addpath(fullfile(h,'BIOSIG_RS_EQUALRATE_SHIM')); end
for i=a:b
 sid=items{i}; o=fullfile(out,[ds '_' sid '.mat']); if isfile(o), continue, end
 [X,y,fs,T]=bfun('B_load',cfg,ds,sid); [X,y,T]=bfun('B_commonPreprocess',X,y,fs,T,cfg); folds=zeros(numel(y),10); for r=1:10, folds(:,r)=bfun('B_stratifiedFolds',y,5,cfg.rngSeed+100*r); end
 X=single(X); save(o,'X','y','folds','-v7'); fprintf('%s %s %d\n',ds,sid,numel(y));
end
end
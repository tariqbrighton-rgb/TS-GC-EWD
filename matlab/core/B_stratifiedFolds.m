function folds=B_stratifiedFolds(y,K,seed)
% Save and reuse the identical fold assignment for every classifier.
old=rng;cleanup=onCleanup(@()rng(old));rng(seed,'twister');
folds=zeros(numel(y),1);
for cl=[1 2]
    idx=find(y==cl);idx=idx(randperm(numel(idx)));
    for i=1:numel(idx),folds(idx(i))=mod(i-1,K)+1;end
end
end

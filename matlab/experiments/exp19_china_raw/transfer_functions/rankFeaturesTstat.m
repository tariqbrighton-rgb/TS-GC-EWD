function idx = rankFeaturesTstat(X, y, maxFeatures)
    y = y(:);
    cls = unique(y);
    if numel(cls) ~= 2
        idx = 1:min(size(X,2), maxFeatures);
        return;
    end
    X1 = X(y==cls(1),:);
    X2 = X(y==cls(2),:);
    m1 = mean(X1,1); m2 = mean(X2,1);
    v1 = var(X1,0,1); v2 = var(X2,0,1);
    n1 = size(X1,1); n2 = size(X2,1);
    score = abs(m1 - m2) ./ sqrt(v1./max(n1,1) + v2./max(n2,1) + eps);
    [~, order] = sort(score, 'descend');
    cap = min([maxFeatures, size(X,2), max(1, floor(size(X,1)/2))]);
    idx = order(1:cap);
end

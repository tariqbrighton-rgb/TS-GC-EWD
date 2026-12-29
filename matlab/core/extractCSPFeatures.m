function F = extractCSPFeatures(X, W)
    nTrial = size(X,1);
    nFeat = size(W,2);
    F = zeros(nTrial, nFeat);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Z = W' * Xi;
        v = var(Z,0,2);
        F(i,:) = log((v ./ (sum(v) + eps)) + eps)';
    end
end

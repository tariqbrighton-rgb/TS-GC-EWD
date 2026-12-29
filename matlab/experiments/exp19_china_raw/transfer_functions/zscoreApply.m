function Z = zscoreApply(X, mu, sigma)
    Z = (X - mu) ./ sigma;
end

function met = computeMetrics(ytrue, yhat, score)
    ytrue = double(ytrue(:));
    yhat = double(yhat(:));
    met = struct();
    met.Accuracy = mean(ytrue == yhat);
    met.BalancedAccuracy = balancedAccuracy(ytrue, yhat);
    met.Kappa = cohenKappa(ytrue, yhat);
    met.AUC = binaryAUC(ytrue, score, 2);
end

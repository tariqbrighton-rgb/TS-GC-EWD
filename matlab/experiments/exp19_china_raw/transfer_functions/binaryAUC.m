function auc = binaryAUC(y, score, posClass)
    y = y(:);
    score = score(:);
    ok = isfinite(score);
    y = y(ok); score = score(ok);
    pos = y == posClass;
    nPos = sum(pos); nNeg = sum(~pos);
    if nPos == 0 || nNeg == 0
        auc = NaN;
        return;
    end
    ranks = tiedRankLocal(score);
    auc = (sum(ranks(pos)) - nPos*(nPos+1)/2) / (nPos*nNeg);
end

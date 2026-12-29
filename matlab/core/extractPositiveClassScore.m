function s = extractPositiveClassScore(score, yhat)
    if isempty(score)
        s = double(yhat == 2);
    elseif size(score,2) >= 2
        s = score(:,end);
    else
        s = score(:);
    end
    s = double(s(:));
end

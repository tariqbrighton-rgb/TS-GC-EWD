function q = weightedQuantile(x,w,probs)
    [x,ord] = sort(x(:)); w = w(ord); cw = cumsum(w)/sum(w); q = zeros(size(probs));
    for i = 1:numel(probs)
        idx = find(cw>=probs(i),1,'first');
        if isempty(idx), q(i) = x(end); else, q(i) = x(idx); end
    end
end

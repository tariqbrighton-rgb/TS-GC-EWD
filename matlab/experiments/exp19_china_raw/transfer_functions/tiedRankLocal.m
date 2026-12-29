function r = tiedRankLocal(x)
    [xs, order] = sort(x(:));
    r = zeros(size(x(:)));
    i = 1;
    while i <= numel(xs)
        j = i;
        while j < numel(xs) && xs(j+1) == xs(i)
            j = j + 1;
        end
        r(order(i:j)) = (i + j)/2;
        i = j + 1;
    end
end

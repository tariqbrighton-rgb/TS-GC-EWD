function b = enforceIncreasingBoundaries(b, fs)
    b = b(:)';
    b(1) = 0;
    b(end) = fs/2;
    for i = 2:numel(b)
        if b(i) <= b(i-1) + 0.25
            b(i) = b(i-1) + 0.25;
        end
    end
    if b(end-1) >= fs/2
        b(end-1) = fs/2 - 0.25;
    end
end

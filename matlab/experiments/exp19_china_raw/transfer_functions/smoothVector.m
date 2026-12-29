function y = smoothVector(x, win)
    % Robust moving-average smoother used by CS-PMD evidence curves.
    % This local function is included so the script is fully self-contained.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    if nargin < 2 || isempty(win) || ~isfinite(win)
        y = x;
    else
        win = max(1, round(win));
        if win <= 1 || numel(x) <= 2
            y = x;
        else
            if mod(win, 2) == 0
                win = win + 1;
            end
            win = min(win, numel(x));
            if mod(win, 2) == 0
                win = max(1, win - 1);
            end
            if exist('smoothdata', 'file') == 2
                y = smoothdata(x, 'movmean', win);
            else
                pad = floor(win/2);
                xp = [repmat(x(1), 1, pad), x, repmat(x(end), 1, pad)];
                kernel = ones(1, win) / win;
                y = conv(xp, kernel, 'valid');
            end
        end
    end
    if wasColumn
        y = y(:);
    end
end

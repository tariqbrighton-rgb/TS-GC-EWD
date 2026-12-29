function csp = trainCSP(X, y, pairs, reg)
    % X: trials x channels x time
    classes = unique(y(:));
    if numel(classes) ~= 2
        error('CSP requires exactly two classes.');
    end
    C1 = meanCovariance(X(y==classes(1),:,:));
    C2 = meanCovariance(X(y==classes(2),:,:));
    nC = size(C1,1);
    C1 = (1-reg)*C1 + reg*eye(nC)/nC;
    C2 = (1-reg)*C2 + reg*eye(nC)/nC;
    Csum = C1 + C2 + reg*eye(nC)/nC;
    [V,D] = eig(C1, Csum);
    [~, order] = sort(diag(D), 'descend');
    V = real(V(:,order));
    pairs = min(pairs, floor(nC/2));
    W = [V(:,1:pairs), V(:,end-pairs+1:end)];
    csp = struct('W', W, 'classes', classes);
end

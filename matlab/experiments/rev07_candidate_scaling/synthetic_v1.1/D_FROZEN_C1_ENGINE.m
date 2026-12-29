function varargout=D_FROZEN_C1_ENGINE(action,varargin)
% READ-ONLY reproduction of original C1 local signal-processing functions.
% The copied core/controls below are BYTE-FOR-BYTE unchanged from RUN_EXPERIMENT_C.m.
% The dispatch function is new. The C1 source itself is preserved separately.
switch lower(char(action))
    case 'learn'
        varargout{1}=learnTSGCEWDModel(varargin{:});
    case 'filter'
        varargout{1}=applyTSGCEWDFilterBank(varargin{:});
    case 'uniform'
        varargout{1}=C_equalWidthBoundaries(varargin{:});
    case 'psd'
        [varargout{1},varargout{2}]=C_psdQuantileBoundaries(varargin{:});
    case 'filters'
        varargout{1}=buildTightFilters(varargin{:});
    otherwise
        error('D:FrozenEngineAction','Unrecognised frozen C1 engine action: %s',char(action));
end
end

% BEGIN EXACT ORIGINAL C1 EQUAL-WIDTH CONTROL
function b=C_equalWidthBoundaries(K,fs,cutoff)
assert(K>=2 && cutoff<fs/2,'Invalid K / residual cutoff');
% K signal modes across the same 0--cutoff range. The first 4Hz are
% common-preprocessed away, but this matches the TS-GC-EWD filter support.
interior=linspace(0,cutoff,K+1);
b=[interior fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

% BEGIN EXACT ORIGINAL C1 PSD QUANTILE CONTROL
function [b,fellBack]=C_psdQuantileBoundaries(Xtrain,fs,K,cfg)
% Only TRAINING EEG is used; boundaries depend on spectral POWER but not
% coherence, trial-stability evidence, or class labels.
fellBack=false;
N=size(Xtrain,3);nfft=max(512,2^nextpow2(N));
f=(0:nfft/2)*fs/nfft;
mask=f>=cfg.bandHz(1) & f<=cfg.bandHz(2);
fb=f(mask);mass=zeros(1,numel(fb));
for i=1:size(Xtrain,1)
    F=fft(squeeze(Xtrain(i,:,:)),nfft,2);
    v=abs(F(:,1:nfft/2+1)).^2;
    mass=mass+sum(v(:,mask),1);
end
mass=max(mass,0)+eps;
cumulative=cumsum(mass)./sum(mass);
edges=zeros(1,K-1);
for ii=1:K-1
    [~,idx]=min(abs(cumulative-ii/K));
    edges(ii)=fb(idx);
end
% Strictly increasing, and no boundary placed at/beyond 40 Hz.
% If quantiles collide due to concentrated peaks, use a documented
% equal-width fall-back for the PSD-only control (no test-set access).
if any(diff([0 edges cfg.residualCutoffHz])<0.5)
    eq=C_equalWidthBoundaries(K,fs,cfg.residualCutoffHz);
    b=eq;fellBack=true;return
end
b=[0 edges cfg.residualCutoffHz fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

% BEGIN EXACT ORIGINAL C1 LEARNER, FILTER BANK AND LOCAL HELPERS
function model = learnTSGCEWDModel(X, fs, cfg)
    % X: trials x channels x time
    % This function uses the corrected synthetic-stage CS-PMD automatic-K logic.
    % It does not use labels, validation trials, true K, or true boundaries.
    [nTrial, nChan, nT] = size(X);
    nfft = max(512, 2^nextpow2(nT));
    fFull = (0:(nfft/2)) * fs / nfft;
    bandMask = fFull >= cfg.evidenceBandHz(1) & fFull <= cfg.evidenceBandHz(2);
    f = fFull(bandMask);
    nF = numel(f);

    Psum = zeros(1, nF);
    trialMeanP = zeros(nTrial, nF);
    Fcoef = complex(zeros(nTrial, nChan, nF));

    for r = 1:nTrial
        Xi = squeeze(X(r,:,:));              % channels x time
        Fi = fft(Xi, nfft, 2);
        Fi = Fi(:, 1:(nfft/2+1));
        FiBand = Fi(:, bandMask);
        Pi = abs(FiBand).^2;
        PiNorm = Pi ./ (sum(Pi, 2) + eps);
        Psum = Psum + sum(PiNorm, 1);
        trialMeanP(r,:) = mean(PiNorm, 1);
        Fcoef(r,:,:) = FiBand;
    end

    Pbar = Psum ./ (nTrial * nChan + eps);

    kappa = zeros(1, nF);
    for fi = 1:nF
        A = squeeze(Fcoef(:,:,fi));           % trials x channels
        S = (A' * A) ./ max(nTrial, 1);       % Hermitian cross-spectral matrix
        trS = real(trace(S));
        if trS <= eps
            kappa(fi) = 0;
        else
            ev = eig((S + S')/2);
            kappa(fi) = max(real(ev)) / (trS + eps);
        end
    end

    stab = zeros(1, nF);
    for fi = 1:nF
        mu = mean(trialMeanP(:,fi));
        sd = std(trialMeanP(:,fi));
        stab(fi) = 1 / (1 + sd/(mu + eps));
    end

    Pn = normalize01(smoothVector(Pbar, cfg.consensusSmoothBins));
    Kn = normalize01(smoothVector(kappa, cfg.consensusSmoothBins));
    Sn = normalize01(smoothVector(stab, cfg.consensusSmoothBins));

    Q = (Pn .^ cfg.alphaPower) .* ((cfg.consensusFloor + Kn) .^ cfg.betaCoherence) .* ...
        ((cfg.consensusFloor + Sn) .^ cfg.gammaStability);
    Q = normalize01(smoothVector(Q, cfg.consensusSmoothBins));

    [peakAnchors, Ksignal, sel] = estimateKandPeaks_CSPMD(f, Q, Pn, Kn, Sn, cfg);
    peakAnchors = sort(peakAnchors(:)');

    internalBoundaries = zeros(1, max(Ksignal-1,0));
    for i = 1:(Ksignal-1)
        internalBoundaries(i) = svmbBoundary(f, Q, Pn, Kn, Sn, peakAnchors(i), peakAnchors(i+1), cfg);
    end

    boundariesHz = [0, internalBoundaries, cfg.residualCutoffHz, fs/2];
    boundariesHz = enforceIncreasingBoundaries(boundariesHz, fs);

    model = struct();
    model.fEvidence = f;
    model.Pn = Pn;
    model.Kn = Kn;
    model.Sn = Sn;
    model.Q = Q;
    model.peakAnchorsHz = peakAnchors;
    model.peakScores = sel.peakQuality;
    model.boundariesHz = boundariesHz;
    model.Ksignal = Ksignal;                  % signal K from CS-PMD peak anchors
    model.Ktotal = numel(boundariesHz) - 1;    % includes residual filter
    model.residualModes = model.Ktotal - model.Ksignal;
    model.modeDiscovery = sel.modeDiscovery;
    model.boundarySource = "SVMB-" + sel.boundarySource;
    model.fallbackUsed = sel.fallbackUsed;
    model.KSelectionScore = sel.KSelectionScore;
end

function [peaks,Ksig,sel] = estimateKandPeaks_CSPMD(f,q,p,c,s,cfg)
    % Coherence-Stability Persistent Mode Discovery (CS-PMD), adapted from
    % the corrected synthetic validation code. No true K or true boundary is used.
    q = normalize01(q(:).');
    p = normalize01(p(:).');
    c = normalize01(c(:).');
    s = normalize01(s(:).');
    f = f(:).';

    minK = min(cfg.K_signal_range);
    maxK = max(cfg.K_signal_range);
    df = mean(diff(f));

    support = normalize01(0.50*q + 0.18*p + 0.18*c + 0.14*s);
    csGate = 0.35 + 0.35*c + 0.30*s;
    robustSupport = normalize01(support .* csGate);

    scaleWins = unique(max(3, round(cfg.consensusSmoothBins .* cfg.persistenceScales)));
    for ii = 1:numel(scaleWins)
        if mod(scaleWins(ii),2)==0, scaleWins(ii)=scaleWins(ii)+1; end
    end
    scaleCurves = zeros(numel(scaleWins),numel(f));
    for ii = 1:numel(scaleWins)
        scaleCurves(ii,:) = normalize01(smoothVector(robustSupport,scaleWins(ii)));
    end

    fine = scaleCurves(1,:);
    ispk = false(size(fine));
    ispk(2:end-1) = fine(2:end-1)>fine(1:end-2) & fine(2:end-1)>=fine(3:end);
    loc = find(ispk);

    if ~isempty(loc)
        localProm = zeros(size(loc));
        for ii = 1:numel(loc)
            j = loc(ii);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            localProm(ii) = fine(j) - min(fine(L:R));
        end
        minAbs = max(cfg.peakAbsThreshold, cfg.peakRelativeThreshold*max(fine));
        keep = fine(loc)>=minAbs & localProm>=cfg.peakLocalPromFrac;
        loc = loc(keep);
    end

    numDetected = numel(loc);
    fallbackUsed = false;
    source = "CS-PMD-persistent";

    if isempty(loc)
        fallbackUsed = true;
        source = "CS-PMD-weighted-cluster-fallback";
        Ksig = minK;
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    else
        candF = f(loc);
        candFine = fine(loc);
        candP = interp1(f,p,candF,'linear','extrap');
        candC = interp1(f,c,candF,'linear','extrap');
        candS = interp1(f,s,candF,'linear','extrap');

        candPersistence = zeros(size(candF));
        for jj = 1:numel(candF)
            hits = 0;
            vals = zeros(1,numel(scaleWins));
            for sc = 1:numel(scaleWins)
                yc = scaleCurves(sc,:);
                pk = false(size(yc));
                pk(2:end-1) = yc(2:end-1)>yc(1:end-2) & yc(2:end-1)>=yc(3:end);
                near = find(pk & abs(f-candF(jj))<=cfg.persistenceMatchHz);
                if ~isempty(near)
                    hits = hits + 1;
                    vals(sc) = max(yc(near));
                else
                    [~,nearest] = min(abs(f-candF(jj)));
                    vals(sc) = yc(nearest);
                end
            end
            candPersistence(jj) = 0.60*(hits/numel(scaleWins)) + 0.40*mean(vals);
        end

        candProm = zeros(size(candF));
        for jj = 1:numel(candF)
            j = loc(jj);
            L = max(1,j-round(cfg.peakMinDistanceHz/df));
            R = min(numel(f),j+round(cfg.peakMinDistanceHz/df));
            candProm(jj) = fine(j) - min(fine(L:R));
        end
        candProm = candProm./(max(candProm)+eps); % v1.1: relative to the best candidate (v1.0: min-max)

        peakQuality = candFine .* ...
            (0.35 + 0.25*candC + 0.25*candS + 0.15*candP) .* ...
            (0.50 + 0.50*candPersistence) .* ...
            (0.50 + 0.50*candProm);
        peakQuality = peakQuality./(max(peakQuality)+eps); % v1.1: relative to the best candidate (v1.0: min-max)

        qualityFloor = max(cfg.peakQualityMinFrac, 0.20*max(peakQuality));
        keep = candPersistence >= cfg.persistenceMin & peakQuality >= qualityFloor;
        if sum(keep) < minK
            keep = peakQuality >= qualityFloor;
        end

        candF = candF(keep);
        peakQuality = peakQuality(keep);

        if numel(candF) < minK
            fallbackUsed = true;
            source = "CS-PMD-coverage-repair";
            Ksig = minK;
            peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
            peakQuality = ones(size(peaks));
        else
            [~,ord] = sort(peakQuality,'descend');
            candF = candF(ord); peakQuality = peakQuality(ord);
            selected = [];
            selectedQ = [];
            for jj = 1:numel(candF)
                if isempty(selected) || all(abs(candF(jj)-selected)>=cfg.peakMinDistanceHz)
                    selected(end+1) = candF(jj); %#ok<AGROW>
                    selectedQ(end+1) = peakQuality(jj); %#ok<AGROW>
                end
                if numel(selected) >= maxK, break; end
            end
            selected = selected(:).'; selectedQ = selectedQ(:).';

            if numel(selected) < minK
                fallbackUsed = true;
                source = "CS-PMD-cluster-repair";
                Ksig = minK;
                peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
                peakQuality = ones(size(peaks));
            else
                maxCandK = min(numel(selected),maxK);
                totalQ = sum(selectedQ(1:maxCandK)) + eps;
                cumQ = cumsum(selectedQ(1:maxCandK)) / totalQ;
                Kcoverage = find(cumQ >= cfg.peakEnergyCoverage, 1, 'first');
                if isempty(Kcoverage), Kcoverage = maxCandK; end
                Kcoverage = max(minK,min(Kcoverage,maxCandK));

                bestScore = -inf;
                bestK = Kcoverage;
                for K = minK:maxCandK
                    pk = sort(selected(1:K));
                    qk = selectedQ(1:K);
                    sepPenalty = 0;
                    if K>1
                        sepPenalty = sum(max(0,cfg.mergeMinModeWidthHz-diff(pk))) / cfg.mergeMinModeWidthHz;
                    end
                    coverageGain = sum(qk)/totalQ;
                    score = coverageGain - cfg.modelPenalty*K - 0.08*sepPenalty;
                    if K == Kcoverage
                        score = score + 0.04;
                    end
                    if score > bestScore
                        bestScore = score;
                        bestK = K;
                    end
                end

                Ksig = bestK;
                % CRITICAL: quality and anchor must retain their pairing after sort.
                [peaks, peakSortOrder] = sort(selected(1:Ksig));
                peakQuality = selectedQ(peakSortOrder);
            end
        end
    end

    if numel(peaks) > minK
        [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,robustSupport,peaks,peakQuality,cfg,minK);
    end

    Ksig = numel(peaks);
    if numel(unique(round(peaks,3))) < Ksig
        fallbackUsed = true;
        source = "CS-PMD-quantile-repair";
        peaks = evidenceClusterPeaks(f,robustSupport,Ksig);
        peakQuality = ones(size(peaks));
    end

    sel = struct();
    sel.K_signal = Ksig;
    sel.fallbackUsed = fallbackUsed;
    sel.numDetectedPeaks = numDetected;
    sel.peaksHz = peaks;
    sel.peakQuality = peakQuality;
    sel.boundarySource = source;
    sel.modeDiscovery = "CS-PMD-autoK-synthetic-matched";
    sel.KSelectionScore = sum(interp1(f,robustSupport,peaks,'linear','extrap')) - cfg.modelPenalty*Ksig;
end

function [peaks,peakQuality] = mergeWeakOrShallowPeaks(f,support,peaks,peakQuality,cfg,minK)
    [peaks, peakSortOrder] = sort(peaks(:).');
    peakQuality = peakQuality(:).';
    if numel(peakQuality) ~= numel(peaks)
        peakQuality = interp1(f,support,peaks,'linear','extrap');
    else
        peakQuality = peakQuality(peakSortOrder);
    end

    changed = true;
    while changed && numel(peaks) > minK
        changed = false;
        K = numel(peaks);
        removeIdx = [];

        for i = 2:K-1
            neigh = max(peakQuality([i-1 i+1]));
            if peakQuality(i) < cfg.mergeWeakPeakRatio * neigh
                removeIdx = i;
                break;
            end
        end

        if isempty(removeIdx)
            d = diff(peaks);
            [minD,di] = min(d);
            if minD < cfg.mergeMinModeWidthHz
                if peakQuality(di) <= peakQuality(di+1)
                    removeIdx = di;
                else
                    removeIdx = di+1;
                end
            end
        end

        if isempty(removeIdx)
            for i = 1:K-1
                idx = f>=peaks(i) & f<=peaks(i+1);
                if any(idx)
                    valley = min(support(idx));
                    pkMin = min(peakQuality(i),peakQuality(i+1));
                    depth = pkMin - valley;
                    if depth < cfg.mergeShallowValleyFrac * max(peakQuality)
                        if peakQuality(i) <= peakQuality(i+1)
                            removeIdx = i;
                        else
                            removeIdx = i+1;
                        end
                        break;
                    end
                end
            end
        end

        if ~isempty(removeIdx) && numel(peaks)-1 >= minK
            peaks(removeIdx) = [];
            peakQuality(removeIdx) = [];
            changed = true;
        end
    end
end

function peaks = evidenceClusterPeaks(f,score,K)
    f = f(:); score = normalize01(score(:));
    w = score.^2; w(score<0.05) = 0;
    if sum(w)<=eps
        peaks = linspace(min(f)+1,max(f)-1,K);
        return;
    end
    w = w/sum(w);
    centres = weightedQuantile(f,w,linspace(0.15,0.85,K));
    centres = centres(:)';
    for iter = 1:60
        D = abs(f-centres);
        [~,lab] = min(D,[],2);
        newC = centres;
        for k = 1:K
            id = lab==k;
            if sum(w(id))>eps
                newC(k) = sum(f(id).*w(id))/sum(w(id));
            end
        end
        newC = sort(newC);
        if max(abs(newC-centres))<1e-4, break; end
        centres = newC;
    end
    D = abs(f-centres); [~,lab] = min(D,[],2);
    peaks = zeros(1,K);
    for k = 1:K
        id = lab==k;
        if ~any(id)
            peaks(k) = centres(k);
        else
            ff = f(id); ss = score(id); [~,mx] = max(ss); peaks(k) = ff(mx);
        end
    end
    peaks = sort(peaks);
end

function q = weightedQuantile(x,w,probs)
    [x,ord] = sort(x(:)); w = w(ord); cw = cumsum(w)/sum(w); q = zeros(size(probs));
    for i = 1:numel(probs)
        idx = find(cw>=probs(i),1,'first');
        if isempty(idx), q(i) = x(end); else, q(i) = x(idx); end
    end
end

function bhz = svmbBoundary(f,curve,pbar,kappa,stab,lp,rp,cfg)
    f = f(:).'; curve = curve(:).'; pbar = pbar(:).'; kappa = kappa(:).'; stab = stab(:).';
    L = lp + cfg.valleyGuardHz; R = rp - cfg.valleyGuardHz;
    if R<=L, bhz = (lp+rp)/2; return; end
    idx = f>=L & f<=R;
    if ~any(idx), bhz = (lp+rp)/2; return; end
    ff = f(idx);
    V = 0.55*normalize01(curve(idx)) + 0.20*normalize01(pbar(idx)) + ...
        0.15*normalize01(kappa(idx)) + 0.10*normalize01(stab(idx));
    V = normalize01(V);
    thr = min(V) + cfg.valleyQuantile*(max(V)-min(V)+eps);
    low = V<=thr;
    if ~any(low)
        [~,ord] = sort(V,'ascend'); low = false(size(V));
        low(ord(1:max(3,round(cfg.lowValleyFallbackFrac*numel(ord))))) = true;
    end
    fLow = ff(low); vLow = V(low);
    mid = (lp+rp)/2; span = max(rp-lp,eps);
    mass = (max(vLow)-vLow+eps).*exp(-cfg.centerBiasStrength*((fLow-mid)./(0.5*span)).^2) ./ ...
           (1+cfg.balancePenaltyStrength*abs(fLow-mid)./(0.5*span));
    if sum(mass)<=eps, bhz = median(fLow); else, bhz = sum(fLow.*mass)/sum(mass); end
    bhz = max(L,min(R,bhz));
end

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

function modes = applyTSGCEWDFilterBank(X, fs, boundariesHz)
    % Smooth tight-frame-like empirical-wavelet filter bank.
    % X: trials x channels x time
    [nTrial, nChan, nT] = size(X);
    K = numel(boundariesHz) - 1;
    modes = zeros(nTrial, nChan, nT, K);

    f = (0:nT-1) * fs / nT;
    fSym = min(f, fs - f);
    tau = 1.50;
    H = buildTightFilters(fSym, boundariesHz, fs, tau);

    for k = 1:K
        mask = H(k,:);
        for r = 1:nTrial
            Xi = squeeze(X(r,:,:));
            Yi = real(ifft(fft(Xi, [], 2) .* mask, [], 2));
            modes(r,:,:,k) = Yi;
        end
    end
end

function H = buildTightFilters(freqFold,b,fs,tau)
    K = numel(b)-1; N = numel(freqFold); U = zeros(K,N);
    for k = 1:K
        if k==1, L = ones(1,N); else, L = smoothRise(freqFold,b(k),tau); end
        if k==K, Rw = ones(1,N); else, Rw = smoothFall(freqFold,b(k+1),tau); end
        U(k,:) = L.*Rw;
    end
    H = U ./ sqrt(sum(U.^2,1)+eps);
    H(:,freqFold<0 | freqFold>fs/2) = 0;
end

function y = smoothRise(f,c,tau)
    y = zeros(size(f)); y(f>=c+tau)=1;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5-0.5*cos(pi*u);
end

function y = smoothFall(f,c,tau)
    y = ones(size(f)); y(f>=c+tau)=0;
    idx=f>c-tau & f<c+tau; u=(f(idx)-(c-tau))/(2*tau);
    y(idx)=0.5+0.5*cos(pi*u);
end

function [Ftr, Fte, names] = trainExtractModeCSP(modesTr, ytr, modesTe, model, cfg)
    Ksig = model.Ksignal;
    Ftr = [];
    Fte = [];
    names = {};
    for k = 1:Ksig
        XkTr = squeeze(modesTr(:,:,:,k));
        XkTe = squeeze(modesTe(:,:,:,k));
        csp = trainCSP(XkTr, ytr, cfg.cspPairs, cfg.cspReg);
        Ft1 = extractCSPFeatures(XkTr, csp.W);
        Ft2 = extractCSPFeatures(XkTe, csp.W);
        Ftr = [Ftr, Ft1]; %#ok<AGROW>
        Fte = [Fte, Ft2]; %#ok<AGROW>
        for j = 1:size(Ft1,2)
            names{end+1} = sprintf('D_Mode%d_CSP%d_LogVar', k, j); %#ok<AGROW>
        end
    end
end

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

function C = meanCovariance(X)
    nTrial = size(X,1);
    nChan = size(X,2);
    C = zeros(nChan,nChan);
    for i = 1:nTrial
        Xi = squeeze(X(i,:,:));
        Ci = Xi * Xi';
        Ci = Ci ./ (trace(Ci) + eps);
        C = C + Ci;
    end
    C = C ./ max(nTrial,1);
end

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

function [Z, mu, sigma] = zscoreTrain(X)
    mu = mean(X, 1);
    sigma = std(X, 0, 1);
    sigma(sigma < 1e-10) = 1;
    Z = (X - mu) ./ sigma;
end

function Z = zscoreApply(X, mu, sigma)
    Z = (X - mu) ./ sigma;
end

function idx = rankFeaturesTstat(X, y, maxFeatures)
    y = y(:);
    cls = unique(y);
    if numel(cls) ~= 2
        idx = 1:min(size(X,2), maxFeatures);
        return;
    end
    X1 = X(y==cls(1),:);
    X2 = X(y==cls(2),:);
    m1 = mean(X1,1); m2 = mean(X2,1);
    v1 = var(X1,0,1); v2 = var(X2,0,1);
    n1 = size(X1,1); n2 = size(X2,1);
    score = abs(m1 - m2) ./ sqrt(v1./max(n1,1) + v2./max(n2,1) + eps);
    [~, order] = sort(score, 'descend');
    cap = min([maxFeatures, size(X,2), max(1, floor(size(X,1)/2))]);
    idx = order(1:cap);
end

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

function met = computeMetrics(ytrue, yhat, score)
    ytrue = double(ytrue(:));
    yhat = double(yhat(:));
    met = struct();
    met.Accuracy = mean(ytrue == yhat);
    met.BalancedAccuracy = balancedAccuracy(ytrue, yhat);
    met.Kappa = cohenKappa(ytrue, yhat);
    met.AUC = binaryAUC(ytrue, score, 2);
end

function b = balancedAccuracy(y, yh)
    classes = unique(y(:));
    rec = nan(numel(classes),1);
    for i = 1:numel(classes)
        mask = y == classes(i);
        rec(i) = mean(yh(mask) == classes(i));
    end
    b = mean(rec, 'omitnan');
end

function k = cohenKappa(y, yh)
    classes = unique([y(:); yh(:)]);
    C = zeros(numel(classes));
    for i = 1:numel(classes)
        for j = 1:numel(classes)
            C(i,j) = sum(y == classes(i) & yh == classes(j));
        end
    end
    n = sum(C(:));
    if n == 0, k = NaN; return; end
    po = trace(C) / n;
    pe = sum(sum(C,2) .* sum(C,1)') / (n^2);
    k = (po - pe) / (1 - pe + eps);
end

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

function y = normalize01(x)
    % Robust min-max normalization to [0, 1].
    % Keeps NaNs out of the scaling calculation and replaces nonfinite output by 0.
    wasColumn = iscolumn(x);
    x = double(x(:).');
    finiteMask = isfinite(x);
    y = zeros(size(x));
    if any(finiteMask)
        xf = x(finiteMask);
        xmin = min(xf);
        xmax = max(xf);
        den = xmax - xmin;
        if den > eps
            y(finiteMask) = (xf - xmin) ./ den;
        else
            y(finiteMask) = 0;
        end
    end
    y(~isfinite(y)) = 0;
    if wasColumn
        y = y(:);
    end
end

function s = vectorToString(v)
    if isempty(v)
        s = '[]';
    else
        s = ['[', sprintf('%.2f ', v), ']'];
        s = strrep(s, ' ]', ']');
    end
end



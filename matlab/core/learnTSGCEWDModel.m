function model = learnTSGCEWDModel(X, fs, cfg)
    % X: trials x channels x time
    % This function uses the corrected synthetic-stage CS-PMD automatic-K logic.
    % It does not use labels, validation trials, true K, or true boundaries.
    [nTrial, nChan, nT] = size(X);
    % Input checks only; they do not change any calculation.
    assert(all(isfinite(X(:))),'TSGCEWD:MissingValues','The signals contain missing values. Remove these trials first.');
    assert(isfinite(fs) && fs >= 2*cfg.residualCutoffHz+0.5,'TSGCEWD:SamplingRate', ...
        'The sampling rate must be at least %.1f Hz, because the last signal mode ends at %g Hz.',2*cfg.residualCutoffHz+0.5,cfg.residualCutoffHz);
    assert(nTrial >= 2,'TSGCEWD:Trials','At least two trials are needed to measure the trial stability.');
    assert(any(max(X,[],3) > min(X,[],3),'all'),'TSGCEWD:Constant','The signals are constant, so there is no spectrum to learn from.');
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

    % R02 optional ablation: remove a curve at every subsequent stage.
    % This branch is absent in the frozen baseline configuration.
    if isfield(cfg,'R02_omit')
        omit=logical(cfg.R02_omit);
        assert(numel(omit)==3 && ~all(omit),'Invalid ablation flags');
        if omit(1), Pn(:)=0;cfg.alphaPower=0;end
        if omit(2), Kn(:)=0;cfg.betaCoherence=0;end
        if omit(3), Sn(:)=0;cfg.gammaStability=0;end
    end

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
    % Diagnostics only: no modification to spectral learning.
    model.numDetectedPeaks=sel.numDetectedPeaks;
    model.numAfterQuality=sel.numAfterQuality;
    model.numAfterSeparation=sel.numAfterSeparation;
    model.rawKappa=kappa;
    model.rawStability=stab;

end

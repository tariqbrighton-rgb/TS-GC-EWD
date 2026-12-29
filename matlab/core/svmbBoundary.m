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

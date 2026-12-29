function [modes,elapsed,nraw]=E_precompute(X,cfg,ds,sid,kind)
% Decomposes each trial in total isolation; partially completed transforms
% are checkpointed, without pooling trial information or using labels.
folder=fullfile(cfg.outputRoot,'E_TRIAL_INDEPENDENT_CACHE');
if ~isfolder(folder),mkdir(folder);end
name=sprintf('%s_%s_%s_K%d.mat',ds,sid,kind,cfg.EfixedK);
file=fullfile(folder,name);part=[file '.partial.mat'];
[n,C,T]=size(X);sig=[n C T sum(double(X(:))) sum(double(X(:)).^2)];
if isfile(file)
    z=load(file,'modes','elapsed','nraw','sig','cfgK','kindSaved');
    assert(isequal(size(z.modes),[n C T cfg.EfixedK]) && ...
        isequaln(z.sig,sig) && z.cfgK==cfg.EfixedK && strcmp(z.kindSaved,kind), ...
        'Cached signal/config does not match; STOP. Preserve old outputs.');
    modes=z.modes;elapsed=z.elapsed;nraw=z.nraw;
    fprintf('Loaded unchanged %s per-trial cache for %s_%s\n',kind,ds,sid);
    return
end
modes=zeros(n,C,T,cfg.EfixedK,'single');elapsed=zeros(n,1);nraw=zeros(n,1);
startTrial=1;
if isfile(part)
    z=load(part,'modes','elapsed','nraw','sig','cfgK','kindSaved','lastComplete');
    assert(isequal(size(z.modes),[n C T cfg.EfixedK]) && isequaln(z.sig,sig) && ...
        z.cfgK==cfg.EfixedK && strcmp(z.kindSaved,kind) && ...
        z.lastComplete>=0 && z.lastComplete<n,'Invalid resumable cache; STOP');
    modes=z.modes;elapsed=z.elapsed;nraw=z.nraw;
    startTrial=z.lastComplete+1;
    fprintf('Resuming original %s cache for %s_%s at trial %d\n',kind,ds,sid,startTrial);
end
fprintf('Independent trial-wise %s: %s_%s: %d total trials.\n',kind,ds,sid,n);
for i=startTrial:n
    a=tic;
    signal=squeeze(X(i,:,:));
    try
        switch upper(kind)
            case 'MEMD'
                [q,raw]=E_memsTrial(signal,cfg);
            case 'MVMD'
                [q,raw]=E_mvmdTrial(signal,cfg);
            otherwise,error('Unknown decomposition %s',kind);
        end
    catch ME
        error('E_%s participant %s_%s trial %d failed: %s',kind,ds,sid,i,ME.message);
    end
    assert(isequal(size(q),[C T cfg.EfixedK]) && all(isfinite(q(:))), ...
        'Bad %s dimensions/nonfinite modes on trial %d',kind,i);
    modes(i,:,:,:)=single(q);elapsed(i)=toc(a);nraw(i)=raw;
    if mod(i,20)==0 || i==n
        cfgK=cfg.EfixedK;kindSaved=kind;lastComplete=i;
        save(part,'modes','elapsed','nraw','sig','cfgK','kindSaved','lastComplete','-v7.3');
        fprintf('%s %s_%s: checkpoint %d/%d | cumulative %.1f s\n', ...
            kind,ds,sid,i,n,sum(elapsed(1:i)));
    end
end
[ok,msg]=movefile(part,file,'f');assert(ok,'Cache atomic move failed: %s',msg);
end

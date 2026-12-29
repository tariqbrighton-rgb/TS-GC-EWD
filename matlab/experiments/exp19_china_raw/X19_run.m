function X19_run(list,S)
core={'CSP','FBCSP','AutoK','FixedK2_Adaptive','Fixed13','Fixed18','PSD_K2','MEWT'};
for i=1:numel(list),sid=list{i};t=tic;
 for v={'XB','XA'},ver=v{1};evalc('X19_eval(sid,ver,S,core,''core'')');evalc('X19_phys(sid,ver,S)');end
 fprintf('%s core %.0f s\n',sid,toc(t));
end
for i=1:numel(list),sid=list{i};t=tic;evalc('X19_eval(sid,''XB'',S,{''MVMD'',''MEMD''},''iter'')');fprintf('%s iter %.0f s\n',sid,toc(t));end
end
function F_writeComplete(T,filename)
fn=[filename '.partial.csv'];writetable(T,fn);
[ok,msg]=movefile(fn,filename,'f');assert(ok,'F file move failed: %s',msg);
end

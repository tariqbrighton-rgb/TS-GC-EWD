function B_writeComplete(T,file)
% Write to a temporary file then move to avoid misidentifying partial results.
tmp=[file '.partial'];writetable(T,tmp,'FileType','text','Delimiter',',');movefile(tmp,file,'f');
end
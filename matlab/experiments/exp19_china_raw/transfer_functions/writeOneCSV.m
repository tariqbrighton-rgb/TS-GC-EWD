function writeOneCSV(rows,names,pathName)
    if isempty(rows)
        fid=fopen(pathName,'w');
        assert(fid~=-1,'Cannot open output: %s',pathName);
        fprintf(fid,'%s\n',strjoin(names,','));
        fclose(fid);
    else
        T=makeOutputTable(rows,names);
        writetable(T,pathName);
    end
end


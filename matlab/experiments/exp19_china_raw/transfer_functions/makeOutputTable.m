function T=makeOutputTable(rows,names)
    if isempty(rows)
        T=cell2table(cell(0,numel(names)),'VariableNames',names);
    else
        T=cell2table(rows,'VariableNames',names);
    end
end

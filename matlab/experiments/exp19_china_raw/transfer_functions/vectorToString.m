function s = vectorToString(v)
    if isempty(v)
        s = '[]';
    else
        s = ['[', sprintf('%.2f ', v), ']'];
        s = strrep(s, ' ]', ']');
    end
end


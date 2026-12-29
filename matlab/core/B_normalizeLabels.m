function labels=B_normalizeLabels(raw)
if iscell(raw),labels=string(raw(:));
elseif isstring(raw),labels=raw(:);
elseif ischar(raw),labels=string(cellstr(raw));
else,error('Unrecognised channel labels');end
labels=upper(strtrim(labels));
end
function b=C_equalWidthBoundaries(K,fs,cutoff)
assert(K>=2 && cutoff<fs/2,'Invalid K / residual cutoff');
% K signal modes across the same 0--cutoff range. The first 4Hz are
% common-preprocessed away, but this matches the TS-GC-EWD filter support.
interior=linspace(0,cutoff,K+1);
b=[interior fs/2];
assert(numel(b)==K+2 && all(diff(b)>0));
end

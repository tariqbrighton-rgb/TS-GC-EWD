function result=G_modeOverlap(b,ds,sid,r,k)
% Geometric overlap of NOMINAL frequency intervals; not power density.
% Mode 1 [4,boundary], Mode 2 [boundary,40] within evaluated 4-40 Hz.
% b often [0, boundary, residualCutoff, fs/2]
lo=[4,max(4,b(2))];hi=[min(40,b(2)),40];
rg=[8 13;13 30]; names={'mu_8_13_Hz','beta_13_30_Hz'};
result=cell(4,10);row=0;
for m=1:2
  for ib=1:2
    row=row+1;
    frac=max(0,min(hi(m),rg(ib,2))-max(lo(m),rg(ib,1)))/diff(rg(ib,:));
    result(row,:)={ds,sid,r,k,m,lo(m),hi(m),names{ib},frac,b(2)};
  end
end
end

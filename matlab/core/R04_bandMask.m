function m=R04_bandMask(f,b,ib)
if ib==1,m=f>=b(1)&f<=b(2);else,m=f>b(1)&f<=b(2);end
end
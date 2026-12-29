function d=R04_db(b,p)
d=nan(size(b));good=isfinite(b)&isfinite(p)&b>0&p>0;d(good)=10*(log10(p(good))-log10(b(good)));
end
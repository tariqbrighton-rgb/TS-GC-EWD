function w=R04_weights(H2,p,mask)
if ~any(mask)||sum(p(mask))<=0,w=nan(size(H2,1),1);return;end
w=H2(:,mask)*p(mask)'/sum(p(mask));assert(all(isfinite(w))&&all(w>=-1e-10)&&abs(sum(w)-1)<1e-8,'Filter power-share invariant failed');
end

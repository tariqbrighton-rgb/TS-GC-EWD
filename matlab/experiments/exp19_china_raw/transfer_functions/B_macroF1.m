function f=B_macroF1(y,yhat)
f=zeros(2,1);
for ii=1:2
    tp=sum(y==ii & yhat==ii);fp=sum(y~=ii & yhat==ii);fn=sum(y==ii & yhat~=ii);
    den=2*tp+fp+fn;f(ii)=0;
    if den>0,f(ii)=2*tp/den;end
end
f=mean(f);
end

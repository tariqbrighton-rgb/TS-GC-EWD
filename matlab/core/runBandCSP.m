function [Ftrain,Ftest] = runBandCSP(Xtrain,Xtest,ytrain,fs,bands,cfg)
    Ftrain=[];Ftest=[];
    for bi=1:size(bands,1)
        Xt=bandpassEpochs(Xtrain,fs,bands(bi,:));
        Xe=bandpassEpochs(Xtest,fs,bands(bi,:));
        mdl=trainCSP(Xt,ytrain,cfg.cspPairs,cfg.cspReg);
        Ft=extractCSPFeatures(Xt,mdl.W);
        Fe=extractCSPFeatures(Xe,mdl.W);
        Ftrain=[Ftrain Ft]; %#ok<AGROW>
        Ftest=[Ftest Fe]; %#ok<AGROW>
    end
end

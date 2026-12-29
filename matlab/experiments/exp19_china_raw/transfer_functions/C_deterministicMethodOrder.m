function order=C_deterministicMethodOrder(n,seed,r,k,ds,subj)
% Locally restore RNG after method randomisation; fold assignments unaffected.
old=rng;cleanup=onCleanup(@()rng(old)); %#ok<NASGU>
key=sum(double(char([ds '_' subj])));
rng(seed+100000+r*1000+k*20+key,'twister');
order=randperm(n);
end

rng(114,'twister')
B = 100000; n = 34; v = n-1;
q = betaincinv(0.05,v/2,0.5);
c = sqrt(v*(1/q-1));
E = randn(n,B);
for delta = [0 0.5]
    D = delta+E;
    T = sqrt(n)*mean(D,1)./std(D,0,1);
    rate = mean(abs(T)>c);
    mcse = sqrt(rate*(1-rate)/B);
    disp([delta rate mcse])
end

r = [1 4 16];
sdMean = sqrt(0.8^2+0.6^2./r);
for j = 1:numel(r)
    D = 0.5+sdMean(j)*E(1:24,:);
    T = sqrt(24)*mean(D,1)./std(D,0,1);
    q = betaincinv(0.05,23/2,0.5);
    rate = mean(abs(T)>sqrt(23*(1/q-1)));
    disp([r(j) sdMean(j) rate])
end

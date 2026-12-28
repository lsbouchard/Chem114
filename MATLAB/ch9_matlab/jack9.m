t = [0.2; 0.5; 1.1; 2.0; 6.2];  % ns
n = numel(t);
rate = @(x) 1/mean(x);
T = rate(t);
d = zeros(n,1);
for i = 1:n
    d(i) = rate(t((1:n)' ~= i));
end
seJ = sqrt((n-1)/n*sum((d-mean(d)).^2));
biasJ = (n-1)*(mean(d)-T);
pseudo = n*T - (n-1)*d;
disp([t d pseudo])
disp([T seJ biasJ T-biasJ])
assert(abs(std(pseudo)/sqrt(n)-seJ) < 1e-12)
assert(abs(mean(pseudo)-(T-biasJ)) < 1e-12)

idx = dec2base(0:n^n-1,n,n) - '0' + 1;
rates = 1./mean(t(idx),2);
seBoot = std(rates,1);
seProp = std(t)/sqrt(n)/mean(t)^2;
disp([seBoot seProp])
if exist('jackknife','file') && license('test','Statistics_Toolbox')
    dj = jackknife(rate,t);
    assert(max(abs(dj-d)) < 1e-12)
end

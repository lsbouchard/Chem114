% Chem 114, Chapter 9. Run one section at a time or run this file.

%% Quadratic and weighted fits
x = (1:5)';  y = [2; 3.5; 5.5; 7.5; 10];
D = [ones(size(x)), x, x.^2];
b = D\y;
res = y - D*b;
rss = res'*res;
W = diag(sqrt([1 2 1 2 1]));
bw = (W*D(:,1:2))\(W*y);
disp(b');disp([rss bw'])

%% Huber regression
x = [1;2;3;4;5;4];  y = [2;3;5;7;8;12];
D = [ones(size(x)), x];  ols = D\y;  b = ols;
s0 = 0.50;  k = 1.5;
for j = 1:100
    u = (y-D*b)/s0;
    w = k./max(k,abs(u));
    R = diag(sqrt(w));
    next = (R*D)\(R*y);
    change = norm(next-b);  b = next;
    if change < 1e-10*(1+norm(b)), break, end
end
u = (y-D*b)/s0;
assert(norm(D'*max(-k,min(k,u))) < 1e-7)
disp([ols b])

%% Parametric bootstrap for lifetime and rate
rng(114,'twister')
t = [.2 .5 1.1 2 6.2];
n = numel(t);  tauHat = mean(t);  rateHat = 1/tauHat;
B = 100000;
delays = -tauHat*log(rand(n,B));
tauStar = mean(delays,1);
rateStar = 1./tauStar;
disp([mean(tauStar)-tauHat, std(tauStar)])
disp([mean(rateStar)-rateHat, std(rateStar)])

% Chem 114, Chapter 11. Model checking and association.

%% Nested fits
x = [0;0;1;1;2;2;3;3;4;4];
y = [.11;.09;1.12;1.08;2.08;2.12;3.05;3.09;3.86;3.90];
for n = [8 10]
    D = [ones(n,1), x(1:n)];  v = y(1:n);
    b = D\v;  e = v-D*b;  rss = e'*e;
    [levels,~,j] = unique(x(1:n));
    groupMean = accumarray(j,v,[],@mean);
    pure = sum((v-groupMean(j)).^2);
    g = numel(levels);  d1 = g-2;  d2 = n-g;
    F = ((rss-pure)/d1)/(pure/d2);
    tail = betainc(d2/(d2+d1*F),d2/2,d1/2);
    disp([n b' rss pure F tail])
end

%% Combining measurements
mass = [91.161 91.174 91.186 91.188];
sd = [.013 .011 .013 .013];  w = 1./sd.^2;
m = sum(w.*mass)/sum(w);
q = sum(((mass-m)./sd).^2);
tailMass = gammainc(q/2,3/2,'upper');
tailLine = gammainc(4.755636/2,(5-2)/2,'upper');
disp([m sqrt(1/sum(w)) q tailMass tailLine])

%% Grouped Poisson counts
o = [9 9 10 14 6];
pm = @(a) exp(-a)*a.^(0:3)./factorial(0:3);
tail = @(a) gammainc(a,4,'lower');
score = @(a) (o(1:4)*(0:3)')/a - sum(o(1:4)) ...
    + o(5)*exp(-a)*a^3/(6*tail(a));
a = fzero(score,[0.1 10]);
expected = sum(o)*[pm(a) tail(a)];
q = sum((o-expected).^2./expected);
pTail = gammainc(q/2,3/2,'upper');
disp([a q pTail]);disp(expected)

%% Grouped normal counts
o = [12 7 13 8 11 2 13];
edges = [-Inf 62.5:67.5 Inf];
pr = @(b) diff(0.5*erfc((b(1)-edges)/(sqrt(2)*exp(b(2)))));
loss = @(b) -sum(o.*log(pr(b)));
opt = optimset('TolX',1e-9,'TolFun',1e-10);
b = fminsearch(loss,[65 log(3)],opt);
expected = sum(o)*pr(b);
q = sum((o-expected).^2./expected);
pTail = gammainc(q/2,4/2,'upper');
disp([b(1) exp(b(2)) q pTail]);disp(expected)

%% Exact rank permutation test
u = (-2:2)';
dots = perms(u')*u;
pExact = mean(abs(dots) >= 6);
disp(pExact)

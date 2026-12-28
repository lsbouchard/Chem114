x = [4; 5; 6; 7];  y = [1; 2; 3; 4];  % ns
m = numel(x); n = numel(y); N = m+n;
H = (x > y') + 0.5*(x == y');
U = sum(H(:));
a = [x; y];
R = 0.5 + sum(a > a',2) + 0.5*sum(a == a',2);
sets = nchoosek(1:N,m);
U0 = sum(R(sets),2) - m*(m+1)/2;
mu = m*n/2;
pRight = mean(U0 >= U);
pTwo = mean(abs(U0-mu) >= abs(U-mu));
disp([U U/(m*n) pRight pTwo])
assert(U == sum(R(1:m))-m*(m+1)/2)

v = m*n/(N*(N-1))*sum((R-mean(R)).^2);
z = max(0,abs(U-mu)-0.5)/sqrt(v);
pNormal = erfc(z/sqrt(2));
disp([v z pNormal])
assert(abs(v-var(U0,1)) < 1e-12)
if exist('ranksum','file') && license('test','Statistics_Toolbox')
    [pe,~,st] = ranksum(x,y,'method','exact');
    pa = ranksum(x,y,'method','approximate');
    disp([st.ranksum pe pa])
    assert(abs(pe-pTwo) < 1e-10 && abs(pa-pNormal) < 1e-10)
end

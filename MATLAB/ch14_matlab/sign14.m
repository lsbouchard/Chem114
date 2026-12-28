d = [-3 -1 0 1 2 3 4 5 6 7 8 9 11]';
x = sort(d(d~=0)); n = numel(x);
assert(n>0,'No directional observations')
s = sum(x>0); k = (0:n)';
mass = arrayfun(@(j)nchoosek(n,j),k)/2^n;
pRight = sum(mass(k>=s));
pTwo = sum(mass(abs(2*k-n)>=abs(2*s-n)));
disp([n s pRight pTwo])
if exist('signtest','file') && license('test','Statistics_Toolbox')
    ps = signtest(x,0,'method','exact');
    assert(abs(pTwo-ps)<1e-12)
end

z = [-3.1 -1.2 0.8 2.1 3.4 4.6 5.1 6.5 7.3 8.4 9.1 11.5]';
assert(numel(z)==n && issorted(z))
a = (1:floor(n/2))';
cover = 1-2*cumsum(mass(a));
disp([a cover])
j = find(cover>=0.95,1,'last');
interval = [z(j) z(n+1-j)];
disp([median(z) interval cover(j)])

function [B,p,C] = bartlett15(n,s2)
n = double(n(:)); s2 = double(s2(:));
g = numel(n);
assert(g>=2 && numel(s2)==g && isreal([n;s2]))
assert(all(isfinite([n;s2])) && all(n>=2 & n==fix(n)))
assert(all(s2>0),'Check resolution and replication.')
d = n-1; D = sum(d);
pool = sum(d.*s2)/D;
L = sum(d.*log(pool./s2));
C = 1+(sum(1./d)-1/D)/(3*(g-1));
B = max(0,L/C);
p = gammainc(B/2,(g-1)/2,'upper');
end

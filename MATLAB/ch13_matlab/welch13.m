function [F,df,p] = welch13(n,y,s2)
n = n(:); y = y(:); s2 = s2(:);
g = numel(n);
assert(g>=2 && numel(y)==g && numel(s2)==g)
assert(all(isfinite([n;y;s2])) && isreal([n;y;s2]))
assert(all(n>=2 & n==fix(n)) && all(s2>0))
w = n./s2; h = w/sum(w);
center = sum(h.*y);
Q = sum(w.*(y-center).^2);
A = sum((1-h).^2./(n-1));
c = 1+2*(g-2)*A/(g^2-1);
F = Q/((g-1)*c);
df = [g-1 (g^2-1)/(3*A)];
p = betainc(df(2)/(df(2)+df(1)*F),df(2)/2,df(1)/2);
end

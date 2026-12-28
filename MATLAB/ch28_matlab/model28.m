function [r,J,H] = model28(p,t,y,s)
% p = [amplitude; lifetime; baseline]. H is for half chi-square.
assert(iscolumn(t) && isequal(size(t),size(y),size(s)))
assert(all(isfinite([t;y;s])) && all(s>0) && all(t>=0))
assert(isequal(size(p),[3 1]) && all(isfinite(p)) && p(2)>0)
A = p(1); b = p(2); C = p(3);
u = exp(-t/b);
r = (y-A*u-C)./s;
if nargout<2, return, end
v = u.*t/b^2;
J = -[u A*v ones(size(t))]./s;
if nargout<3, return, end
H = J'*J;
h = sum(r.*v./s);
H(1,2) = H(1,2)-h;
H(2,1) = H(2,1)-h;
H(2,2) = H(2,2)-sum(r.*A.*v.*(t/b^2-2/b)./s);
end

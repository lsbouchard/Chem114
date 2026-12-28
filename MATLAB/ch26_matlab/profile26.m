function [chi,p] = profile26(b,t,y,s)
% At a fixed positive lifetime the remaining two parameters are linear.
assert(isscalar(b) && b>0 && iscolumn(t) && all(s>0))
assert(isequal(size(t),size(s),size(y)))
D = [exp(-t/b) ones(size(t))]./s;
assert(rank(D)==2)
ac = D\(y./s);
p = [ac(1);b;ac(2)];
chi = norm(y./s-D*ac)^2;
end

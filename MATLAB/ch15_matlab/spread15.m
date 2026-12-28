function [F,df,p,zbar] = spread15(X,center)
assert(iscell(X) && isvector(X) && numel(X)>=2)
assert(isequal(center,@mean) || isequal(center,@median))
g = numel(X);
n = zeros(1,g); zbar = zeros(1,g); W = 0;
for j = 1:g
    y = X{j};
    assert(isnumeric(y) && isreal(y) && isvector(y))
    y = double(y(:)); n(j) = numel(y);
    assert(n(j)>=2 && all(isfinite(y)))
    z = abs(y-center(y));
    zbar(j) = mean(z);
    W = W + sum((z-zbar(j)).^2);
end
assert(W>0,'No within-group variation in distances.')
N = sum(n);
grand = sum(n.*zbar)/N;
B = sum(n.*(zbar-grand).^2);
df = [g-1 N-g];
F = (B/df(1))/(W/df(2));
if nargout>=3
    p = betainc(df(2)/(df(2)+df(1)*F),df(2)/2,df(1)/2);
end
end

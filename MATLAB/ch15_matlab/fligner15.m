function [K,p,m,r] = fligner15(X)
assert(iscell(X) && isvector(X) && numel(X)>=2)
g = numel(X);
n = cellfun(@numel,X(:));
assert(all(n>=2))
z = cell(g,1);
for j = 1:g
    x = X{j};
    assert(isnumeric(x) && isvector(x) && isreal(x))
    x = double(x(:)); assert(all(isfinite(x)))
    z{j} = abs(x-median(x));
end
z = vertcat(z{:}); N = numel(z);
[~,~,k] = unique(z);
count = accumarray(k,1);
mid = cumsum(count)-(count-1)/2;
r = mid(k);
assert(numel(count)>1,'All distances are identical.')
a = sqrt(2)*erfinv(r/(N+1));
id = repelem((1:g)',n);
m = accumarray(id,a,[],@mean);
K = sum(n.*(m-mean(a)).^2)/var(a);
p = gammainc(K/2,(g-1)/2,'upper');
end

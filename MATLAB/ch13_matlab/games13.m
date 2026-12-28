function out = games13(n,y,s2)
welch13(n,y,s2);  % Check the same input requirements.
n = n(:); y = y(:); v = s2(:)./n;
g = numel(n); pairs = nchoosek(1:g,2);
out = zeros(size(pairs,1),8);
for k = 1:size(pairs,1)
    i = pairs(k,1); j = pairs(k,2);
    d = y(j)-y(i);
    se = sqrt(v(i)+v(j));
    nu = se^4/(v(i)^2/(n(i)-1)+v(j)^2/(n(j)-1));
    tail = @(q) qtail13(q,g,nu);
    p = tail(sqrt(2)*abs(d)/se);
    hi = 8;
    while tail(hi)>0.05
        hi = 2*hi;
    end
    q95 = fzero(@(q) tail(q)-0.05,[0 hi]);
    h = q95*se/sqrt(2);
    out(k,:) = [j i d se nu d-h d+h p];
end
end

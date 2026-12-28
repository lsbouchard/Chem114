function A = adjust12(p)
% Rows follow input order. Columns are Bonferroni, Holm, BH, BY.
assert(isnumeric(p) && isreal(p) && isvector(p) && ~isempty(p))
p = double(p(:));
assert(all(isfinite(p) & p>=0 & p<=1),'Invalid p-value')
[u,ix] = sort(p);
m = numel(p); i = (1:m)';
bon = m*u;
holm = cummax((m-i+1).*u);
bh = cummin(m*u./i,'reverse');
by = sum(1./i)*bh;
A = zeros(m,4);
A(ix,:) = min(1,[bon holm bh by]);
end

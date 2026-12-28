function [y,threshold] = haar26(x,levels,sigma)
% Orthonormal transform, soft threshold and exact synthesis.
assert(iscolumn(x) && isreal(x) && sigma>=0)
assert(levels>=1 && levels==fix(levels) && mod(numel(x),2^levels)==0)
threshold = sigma*sqrt(2*log(numel(x)));
a = x; d = cell(levels,1);
for j = 1:levels
    u = a(1:2:end); v = a(2:2:end);
    a = (u+v)/sqrt(2);
    h = (u-v)/sqrt(2);
    d{j} = sign(h).*max(abs(h)-threshold,0);
end
for j = levels:-1:1
    pair = [a+d{j} a-d{j}]/sqrt(2);
    a = reshape(pair.',[],1);
end
y = a;
end

function out = walk26
rng(114,'twister')
x = randn(100000,1); y = randn(size(x));
R = hypot(x,y); shifted = hypot(x+2,y);
disp([mean(R) mean(R.^2) mean(shifted.^2)])
N = 64; a = 4; n = 50000;
free = zeros(n,1); wall = free;
for j = 1:N
    step = 2*(rand(n,1)<.5)-1;
    free = free+step;
    wall = a-abs(a-wall-step);
end
k = (-N:2:N)';
p = exp(gammaln(N+1)-gammaln((N+k)/2+1) ...
    -gammaln((N-k)/2+1)-N*log(2));
fold = a-abs(a-k);
q = accumarray((fold+N)/2+1,p,size(k));
ph = accumarray((free+N)/2+1,1,size(k))/n;
qh = accumarray((wall+N)/2+1,1,size(k))/n;
assert(abs(sum(q)-1)<1e-11 && max(wall)<=a)
assert(max(abs(q-qh))<.01)
disp([k'*q (k.^2)'*q-(k'*q)^2 mean(wall) var(wall)])
out = struct('R',R,'shifted',shifted,'k',k,'p',p,'q',q,'ph',ph,'qh',qh);
end

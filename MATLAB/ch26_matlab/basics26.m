function out = basics26
a = [4 7 10 12 18 8 7 6 4.5 2.7 13.8]';
disp([mean(a) median(a) std(a) prctile(a,10)])
U = [1 2;3 4]; V = [5 6;7 8];
assert(isequal(U*V,[19 22;43 50]))
assert(isequal(U.*V,[5 12;21 32]))
assert(isequal(U*[6;8],[22;50]))
assert(isequal(U.^V,[1 64;2187 65536]))
z = [1+2i 3-4i];
assert(z*z'==30 && ~isequal(z',z.'))
% Reversible exchange at 0.8 and 0.2 per second.
K = [-.8 .2;.8 -.2]; c0 = [1;0];
t = linspace(0,6,121)';
c = zeros(numel(t),2);
for i = 1:numel(t)
    c(i,:) = (expm(t(i)*K)*c0)';
end
assert(max(abs(sum(c,2)-1))<1e-12)
assert(norm(c(:,1)-(.2+.8*exp(-t)),inf)<1e-12)
err = zeros(46,2);
for i = 1:2
    M = (1+5*(i-1))*K;
    term = eye(2); S = term;
    ref = expm(M);
    err(1,i) = norm(S-ref,'fro');
    for j = 1:45
        term = term*M/j;
        S = S+term;
        err(j+1,i) = norm(S-ref,'fro');
    end
    disp([find(err(:,i)<1e-8,1)-1 err(11,i)])
end
rng(114,'twister')
clean = 20+randn(100,1);
bad = clean; bad(50) = 1e6;
W = [clean bad];
m = median(W);
raw = median(abs(W-m));
robust = raw/.674489750196082;
flag = abs(bad-m(2))>5*robust(2);
disp([mean(W);std(W);m;raw;robust]); disp(find(flag))
assert(flag(50))
x = (2*pi)*rand(10000,1);
running = cumsum([sin(x) sin(x).^2])./(1:numel(x))';
disp(running(end,:))
n = [1 2 3 100]; means = zeros(10000,4);
for j = 1:4
    means(:,j) = mean(rand(10000,n(j)),2);
end
disp(std(means))
out = struct('t',t,'c',c,'err',err,'W',W,'means',means,'run',running);
end

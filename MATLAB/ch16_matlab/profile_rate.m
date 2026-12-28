% Run after decay_fit.m. Refit A and C at each fixed k.
for n = [5 9]
    x = t(1:n); z = y(1:n);
    X = @(k) [exp(-k*x) ones(n,1)];
    Q = @(k) norm((z-X(k)*(X(k)\z))/s)^2;
    opt = optimset('TolX',1e-10);
    [k0,q0] = fminbnd(Q,.1,2,opt);
    gap = @(k) Q(k)-q0-3.84;
    lo = fzero(gap,[.1 k0]);
    hi = fzero(gap,[k0 2]);
    disp([n k0 q0 lo hi])
end

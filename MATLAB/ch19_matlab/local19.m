function [z,value,ok] = local19(fun,z,L,jcase)
value = Inf; ok = false;
clip = @(x) min(L,max(-L,x));
mu = 1; hist = fun(z); avg = hist; j = 0;
while j < 200
    j = j+1;
    if jcase==2 && min(abs([z;sin(z(1));cos(z(2));sum(abs(z))-1]))<3e-4
        return
    end
    [d,H] = derivatives(fun,z);
    fixed = (z==L & d<0) | (z==-L & d>0);
    free = ~fixed;
    if norm(z-clip(z-d),inf)<1e-6, break, end
    [R,flag] = chol(H(free,free)+mu*eye(nnz(free)));
    if flag, mu = 4*mu; continue, end
    h = zeros(2,1);
    h(free) = -(R\(R'\d(free)));
    p = clip(z+h); next = fun(p);
    if next >= hist(end), mu = 4*mu; continue, end
    z = p; mu = mu/2;
    hist(end+1) = next;
    avg(end+1) = mean(hist(max(1,end-4):end));
end
if j<200, value = fun(z); ok = true; end
end
function [d,H] = derivatives(f,z)
a = 1e-4; u = [a;0]; v = [0;a];
d = [f(z+u)-f(z-u); f(z+v)-f(z-v)]/(2*a);
xx = (f(z+u)-2*f(z)+f(z-u))/a^2;
yy = (f(z+v)-2*f(z)+f(z-v))/a^2;
xy = (f(z+u+v)-f(z+u-v)-f(z-u+v)+f(z-u-v))/(4*a^2);
H = [xx xy;xy yy];
end

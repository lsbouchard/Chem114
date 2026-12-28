% Problem 174. Work in angles for the first objective.
f = @(z) z(1)*sin(5*sin(z(2))) - z(2)*sin(5*sin(z(1)));
g = @(z) -abs(sin(z(1))*cos(z(2))) * ...
         exp(.5*abs(1-sqrt(sum(abs(z)))));
[u,F,ma] = localFit(f,[.3;1.4],pi/2);
[w,G,mb] = localFit(g,[1.5;3],10);
disp([sin(u);F]); disp([w;G])
function [z,value,avg] = localFit(fun,z,L)
clip = @(x) min(L,max(-L,x));
mu = 1; hist = fun(z); avg = hist; j = 0;
while j < 200
    j = j+1;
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
    if numel(hist)>=6 && abs(avg(end)-avg(end-1))<1e-6
        [d,~] = derivatives(fun,z);
        if norm(z-clip(z-d),inf)<1e-5, break, end
    end
end
[d,~] = derivatives(fun,z);
if norm(z-clip(z-d),inf)>=1e-5
    error('Check convergence')
end
value = fun(z);
end
function [d,H] = derivatives(f,z)
a = 1e-4; u = [a;0]; v = [0;a];
d = [f(z+u)-f(z-u); f(z+v)-f(z-v)]/(2*a);
xx = (f(z+u)-2*f(z)+f(z-u))/a^2;
yy = (f(z+v)-2*f(z)+f(z-v))/a^2;
xy = (f(z+u+v)-f(z+u-v)-f(z-u+v)+f(z-u-v))/(4*a^2);
H = [xx xy;xy yy];
end

function out = zeros28
f = @(x) x.^3-9*x.^2+2*x+8;
df = @(x) 3*x.^2-18*x+2;
g = @(x) exp(-exp(-x))-x;
dg = @(x) exp(-x).*exp(-exp(-x))-1;
ranges = [-2 0;0 2;8 9]; starts = [-1 2 9];
roots1 = zeros(3,1);
for j = 1:3
    [x,k] = newton(f,df,starts(j));
    [z,~,flag,info] = fzero(f,ranges(j,:));
    assert(flag>0 && abs(x-z)<1e-9)
    disp([x k z info.iterations])
    roots1(j) = z;
end
[x,k] = newton(g,dg,.5);
[z,~,flag,info] = fzero(g,[0 1]);
assert(flag>0 && abs(x-z)<1e-9)
disp([x k z info.iterations])
A = @(x) x.^2-2*x-3;
B = @(x) x.^4-29*x.^2-132;
C = @(x) 5-2*x-exp(-x/4);
D = @(x) 9-4*x-x.^2;
E = @(x) 2*x.^2-x-8;
F = {A B C D E};
brackets = {[-2 0;2 4],[-6 -5;5 6],[-16 -10;0 3],...
            [-7 -4;0 3],[-3 0;0 4]};
Z = zeros(5,2);
for j = 1:5
    for k = 1:2
        Z(j,k) = fzero(F{j},brackets{j}(k,:));
        assert(abs(F{j}(Z(j,k)))<1e-8)
    end
end
disp(Z)
out = struct('roots',roots1,'fixed',x,'Z',Z);
end

function [x,k] = newton(f,df,x)
for k = 0:49
    if abs(f(x))<1e-11, return, end
    d = df(x);
    assert(isfinite(d) && abs(d)>1e-12,'Unsafe slope')
    x = x-f(x)/d;
    assert(isfinite(x),'Invalid iterate')
end
k = 50;
assert(abs(f(x))<1e-11,'No convergence')
end

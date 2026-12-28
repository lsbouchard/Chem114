function out = osc28
% Fit an oscillatory instrument pickup with an unknown frequency.
rng(114,'twister')
t = (0:99)'/50; s = .2;
y = 1.5*cos(2*pi*3.2*t)-.7*sin(2*pi*3.2*t)+s*randn(size(t));
fun = @(p) wave(p,t,y,s);
D = @(f) [cos(2*pi*f*t) sin(2*pi*f*t)];
Q = @(f) norm((y-D(f)*(D(f)\y))/s)^2;
grid = 1:.005:6; profile = arrayfun(Q,grid);
[~,j] = min(profile);
f = fminbnd(Q,grid(j-1),grid(j+1),optimset('TolX',1e-11));
ref = [D(f)\y;f]; q = Q(f);
disp('Profile fit'); disp([ref' q])
[r,J] = fun([1;-.4;3]);
for j = 1:3
    v = zeros(3,1); v(j) = 1e-6; p = [1;-.4;3];
    test = (fun(p+v)-fun(p-v))/(2e-6);
    assert(norm(test-J(:,j))<1e-6)
end
lo = [-3;-3;1]; hi = [3;3;6];
start = [1.4 2.5 3.1 3.4 5.3];
hybrid = zeros(5,4);
local = zeros(5,8); globalfit = zeros(5,5);
loss = @(P) sum(((y'-P(:,1).*cos(2*pi*P(:,3).*t') ...
    -P(:,2).*sin(2*pi*P(:,3).*t'))/s).^2,2);
for j = 1:5
    f0 = start(j);
    p0 = [D(f0)\y;f0];
    [p,L,I] = solve28(fun,p0,'gn',lo,hi);
    local(j,:) = [f0 p' I.chi2 I.steps I.calls L(end,5)];
    fprintf('GN %s\n',I.status)
    if j==3, example = L; end
    [v,B] = search28('ga',loss,lo',hi',5050,j);
    assert(abs(B(end)-norm(fun(v'))^2)<1e-8)
    hit = find(B<=q+1,1);
    if isempty(hit), hit = NaN; end
    globalfit(j,:) = [v B(end) hit];
    [w,~,iw] = solve28(fun,v','lm',lo,hi);
    hybrid(j,:) = [w(3) iw.chi2 iw.steps iw.calls];
    fprintf('Polish %s\n',iw.status)
end
disp(local); disp(globalfit); disp(hybrid); disp(example)
previous = mean(example(end-5:end-1,4));
change = abs(example(end,4)-previous)/max(previous,eps);
disp('Previous five mean and relative change'); disp([previous change])
if exist('OCTAVE_VERSION','builtin')
    assert(abs(change-.5041)<.001)
    assert(sum(local(:,5)<=q+1)==2 && sum(globalfit(:,4)<=q+1)==1)
else
    assert(abs(change-.555)<.001)
assert(sum(local(:,5)<=q+1)==2 && all(globalfit(:,4)>q+1))
end
assert(all(hybrid(:,2)<=q+1))
out = struct('t',t,'y',y,'ref',ref,'grid',grid,'profile',profile,...
    'local',local,'hybrid',hybrid,'globalfit',globalfit,'q',q,'example',example);
end

function [r,J] = wave(p,t,y,s)
a = p(1); b = p(2); f = p(3);
c = cos(2*pi*f*t); v = sin(2*pi*f*t);
r = (y-a*c-b*v)/s;
J = -[c v 2*pi*t.*(-a*v+b*c)]/s;
end

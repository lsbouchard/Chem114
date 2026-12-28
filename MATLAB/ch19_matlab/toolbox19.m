function out = toolbox19()
% Compare cost records and check returned points in the original objective.
out = struct;
% OPTIONAL. Requires Global Optimization Toolbox, plus Optimization
% Toolbox for the final GlobalSearch/MultiStart examples. Run in ch19_matlab.
if isempty(which('ga'))
    disp('Optional solvers unavailable. Run bench19 and fit19.')
    return
end
previous = rng; restore = onCleanup(@()rng(previous));
rng(114,'twister')
L = [5 5]; x0 = -L+2*L.*rand(1,2);
f = @(x) sum(x.^2+20*sin(pi*x).^2);
N = 5050;
[~,sa] = search19('sa',@(X)sum(X.^2+20*sin(pi*X).^2,2),-L,L,N,114);
[~,cg] = search19('ga',@(X)sum(X.^2+20*sin(pi*X).^2,2),-L,L,N,114);
% Measure actual calls. Keep only the first N, with no padding on early exit.
trace = [];
rng(114,'twister')
op = optimoptions('ga','PopulationSize',50,'MaxGenerations',120,...
    'Display','off','UseParallel',false,'UseVectorized',false);
ga(@record,2,[],[],[],[],-L,L,[],op);
gen = cummin(trace); trace = [];
rng(114,'twister')
opt = optimoptions('simulannealbnd','MaxFunctionEvaluations',N,...
    'InitialTemperature',12,'Display','off');
simulannealbnd(@record,x0,-L,L,opt);
ann = cummin(trace);
figure
semilogy(max(sa,1e-15)); hold on
semilogy(max(cg,1e-15)); semilogy(max(gen,1e-15)); semilogy(max(ann,1e-15))
legend('Course SA','Course GA','ga','simulannealbnd'); xlabel('Evaluations')
ylabel('Lowest objective observed')
out.traces = {sa,cg,gen,ann};
disp('Calls retained, final record, first hit. Course SA, course GA, ga, simulannealbnd')
for seq = out.traces
    z = seq{1}; k = find(z<=.01,1);
    if isempty(k), k = Inf; end
    assert(numel(z)<=N && all(diff(z)<=0) && all(isfinite(z)))
    disp([numel(z) z(end) k])
end
% Cross-checks for Problems 177--180, 182, 197, 198 and 200.
rng(1,'twister')
[x,q] = particleswarm(f,2,-L,L); disp([x q]); assert(abs(q-f(x))<1e-10)
banana = @(x) (1-x(1))^2+100*(x(2)-x(1)^2)^2;
[x,q] = ga(banana,2,[],[],[],[],[-3 -3],[3 3],[],op); disp([x q]); assert(abs(q-banana(x))<1e-10)
fa = @(u) u(1)*sin(5*sin(u(2)))-u(2)*sin(5*sin(u(1)));
fb = @(x) -abs(sin(x(1))*cos(x(2)))*exp(.5*abs(1-sqrt(sum(abs(x)))));
[u,q] = ga(fa,2,[],[],[],[],-[1 1]*pi/2,[1 1]*pi/2,[],op);
disp([sin(u) q]); assert(abs(q-fa(u))<1e-10)
[x,q] = ga(fb,2,[],[],[],[],[-10 -10],[10 10],[],op); disp([x q]); assert(abs(q-fb(x))<1e-10)
rng(114,'twister')
t = linspace(0,10,100); y = 500*exp(-t/2)+40+30*randn(size(t));
dec = @(b) sum(((y-b(1)*exp(-t/b(2))-b(3))/30).^2);
rng(1,'twister')
lo = [0 .2 -100]; hi = [1000 10 200];
[x,q] = ga(dec,3,[],[],[],[],lo,hi,[],op);
out.decay = [x q]; assert(abs(q-dec(x))<1e-9)
disp('Toolbox ga decay: A, lifetime, baseline, chi-square'); disp(out.decay)
if ~isempty(which('fmincon'))
    polish = optimoptions('fmincon','Display','off','OptimalityTolerance',1e-9, ...
        'FiniteDifferenceType','central','MaxFunctionEvaluations',2000);
    [xp,qp,flag,info] = fmincon(dec,x,[],[],[],[],lo,hi,[],polish);
    out.polished = [xp qp]; out.extraCalls = info.funcCount;
    disp('After local refinement, then additional objective calls')
    disp(out.polished); disp(out.extraCalls)
    assert(flag>0 && abs(qp-dec(xp))<1e-9 && abs(qp-89.17985755)<1e-4)
end
[x,q] = patternsearch(@(x)(x(1)-3)^2+(x(2)+2)^2,[0 0],[],[],[],[],-L,L);
disp([x q])
assert(norm(x-[3 -2])<1e-4 && q<1e-8)
s = @(x) sin(x(1))*cos(x(2))+sum(x.^2)/100;
[x,q] = surrogateopt(s,[-2 -2],[2 2],optimoptions('surrogateopt',...
    'MaxFunctionEvaluations',30,'PlotFcn',[])); disp([x q])
assert(abs(q-s(x))<1e-10)
if isempty(which('fmincon')), return, end
h = @(x) (x(1)^2+x(2)-11)^2+(x(1)+x(2)^2-7)^2;
prob = createOptimProblem('fmincon','x0',[0 0],'objective',h,'lb',-L,'ub',L);
[x,q] = run(MultiStart,prob,20); disp([x q])
assert(abs(q-h(x))<1e-10)
egg = @(x) -(x(2)+47)*sin(sqrt(abs(x(1)/2+x(2)+47))) ...
           -x(1)*sin(sqrt(abs(x(1)-x(2)-47)));
prob = createOptimProblem('fmincon','x0',[0 0],'objective',egg,...
    'lb',[-512 -512],'ub',[512 512]);
[x,q] = run(GlobalSearch,prob); disp([x q])
out.egg = [x q]; assert(abs(q-egg(x))<1e-9)
    function v = record(x)
        v = f(x);
        if numel(trace)<N, trace(end+1,1) = v; end
    end
end

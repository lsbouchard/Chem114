a = 0.05; goal = 0.80; sig = 1; delta = 0.50;
Phi = @(x) 0.5*erfc(-x/sqrt(2));
z = @(p) -sqrt(2)*erfcinv(2*p);
c = z(1-a/2);
pz = @(n) Phi(-c-delta*sqrt(n)/sig) + Phi(delta*sqrt(n)/sig-c);
n0 = ceil(((c+z(goal))*sig/delta)^2);
disp([n0 pz(n0-1) pz(n0)])
halfWidth = 0.25;
nCI = ceil((c*sig/halfWidth)^2);
disp([nCI (c+z(goal))*sig/sqrt(16)])

crit = @(v) sqrt(v*(1/betaincinv(a,v/2,0.5)-1));
cut = @(u,v) crit(v)*sqrt(2*gammaincinv(u,v/2)/v);
pt = @(v,L) integral(@(u) Phi(-cut(u,v)-L) + ...
    Phi(L-cut(u,v)),0,1,'AbsTol',1e-10,'RelTol',1e-9);
paired = @(n) pt(n-1,delta*sqrt(n)/sig);
nPair = 2;
while paired(nPair)<goal
    nPair = nPair+1;
end
disp([nPair paired(nPair-1) paired(nPair)])
if exist('sampsizepwr','file') && license('test','Statistics_Toolbox')
    nt = sampsizepwr('t',[0 sig],delta,goal,[],'Alpha',a);
    assert(nt==nPair)
    v = nt-1; L = delta*sqrt(nt)/sig;
    alt = nctcdf(-crit(v),v,L)+nctcdf(crit(v),v,L,'upper');
    assert(abs(alt-paired(nt))<1e-7)
end

gap = 4; sd = 8;
two = @(m) pt(2*m-2,(gap/sd)*sqrt(m/2));
m = 2;
while two(m)<goal
    m = m+1;
end
disp([m two(m-1) two(m)])
if exist('sampsizepwr','file') && license('test','Statistics_Toolbox')
    mt = sampsizepwr('t2',[0 sd],gap,goal,[],'Alpha',a);
    assert(mt==m)
end

s = [0.8 1 1.2];
for sdPlan = s
    f = @(n) pt(n-1,delta*sqrt(n)/sdPlan);
    n = 2;
    while f(n)<goal
        n = n+1;
    end
    disp([sdPlan f(34) n])
end
keep = 0.90; total = (38:41)';
enough = betainc(keep,nPair,total-nPair+1);
disp([total enough])

r = (1:115)';
n = floor(240./(5+r));
sdPlan = sqrt(0.8^2+0.6^2./r);
prob = arrayfun(@(v,L) pt(v,L),n-1,0.5*sqrt(n)./sdPlan);
[best,j] = max(prob);
disp([r(j) n(j) best])

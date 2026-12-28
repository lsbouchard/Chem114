function out = fit28
[t,y,s] = decay28;
fun = @(p) model28(p,t,y,s);
p0 = [420;3;20];
lo = [-Inf;0;-Inf]; hi = Inf(3,1);
% Check every derivative at a point away from the optimum.
[r,J,H] = fun(p0);
for j = 1:3
    h = 1e-5*max(1,abs(p0(j)));
    v = zeros(3,1); v(j) = h;
    [rp,Jp] = fun(p0+v); [rm,Jm] = fun(p0-v);
    Jfd(:,j) = (rp-rm)/(2*h);
    Hfd(:,j) = (Jp'*rp-Jm'*rm)/(2*h);
end
err = [norm(J-Jfd,'fro')/norm(J,'fro') ...
       norm(H-Hfd,'fro')/norm(H,'fro')];
assert(max(err)<1e-7 && norm(H-H','fro')<1e-10)
disp('Relative derivative errors'); disp(err)
% An independent profile fit, followed by a local interval calculation.
Q = @(b) profile28(b,t,y,s);
opt = optimset('TolX',1e-10);
b = fminbnd(Q,.2,10,opt);
[q,pref] = profile28(b,t,y,s);
[~,J,H] = fun(pref);
[~,R] = qr(J,0);
V = R\(R'\eye(3));
se = sqrt(diag(V));
corr = V./(se*se');
delta = @(b) Q(b)-q-3.841459;
ci = [fzero(delta,[.2 b]) fzero(delta,[b 10])];
disp('Estimate, SE, realized error'); disp([pref se pref-[500;2;40]])
disp('Correlation'); disp(corr)
disp('Chi2, reduced, CI, rate, rate SE')
disp([q q/97 ci 1/b se(2)/b^2])
disp('Observed curvature SE'); disp(sqrt(diag(H\eye(3))))
methods = {'sd','newton','gn','lev','lm'};
paths = cell(1,5);
for j = 1:5
    [p,L,I] = solve28(fun,p0,methods{j},lo,hi);
    assert(strcmp(I.status,'converged') && abs(I.chi2-q)<1e-8)
    assert(all(diff(L(:,4))<0) && norm((p-pref)./se,inf)<1e-4)
    for k = 1:size(L,1)
        assert(abs(norm(fun(L(k,1:3)'))^2-L(k,4))<1e-8)
    end
    paths{j} = L;
    fprintf('%s %s steps %d calls %d rejects %d fallback %d\n',...
        methods{j},I.status,I.steps,I.calls,I.rejects,I.fallback)
end
% Recover truth before using noisy observations.
truep = [500;2;40]; clean = 500*exp(-t/2)+40;
[pclean,~,ic] = solve28(@(x) model28(x,t,clean,s),p0,'lm',lo,hi);
assert(strcmp(ic.status,'converged') && norm(pclean-truep,inf)<1e-4)
% A deliberately poor start forces rejection and tests damping.
[ptest,Ltest,it] = solve28(fun,[600;10;10],'lm',lo,hi);
disp(it)
assert(it.rejects>0 && all(diff(Ltest(:,4))<0) && abs(it.chi2-q)<1e-7)
grid = linspace(1.5,3,250);
profile = arrayfun(Q,grid);
out = struct('t',t,'y',y,'s',s,'p',pref,'se',se,'ci',ci,...
    'q',q,'V',V,'paths',{paths},'grid',grid,'profile',profile);
end

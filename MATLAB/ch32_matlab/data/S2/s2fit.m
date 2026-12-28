function r=s2fit(m,nu,species,show)
% S2FIT  Compare two rotational models for ONE isotopologue.
% nu = column of line centers in cm^-1. m uses the lower-state assignment.
% r=s2fit(m,nu,'HX') or s2fit(m,nu,'CO2'). HX covers HCl and DCl.
% Use the SAME observations for both fits. No toolbox required.
if nargin<4, show=true; end
m=m(:); nu=nu(:); n=numel(m);
assert(isequal(species,'HX') || isequal(species,'CO2'),'Choose HX or CO2.')
assert(isreal(m)&&isreal(nu)&&numel(nu)==n&&n>=5&&all(isfinite([m;nu])),'Need >=5 finite pairs.')
assert(all(m==fix(m)&m~=0)&&numel(unique(m))==n&&min(m)<0&&max(m)>0,'Check m, uniqueness and both branches.')
if strcmp(species,'CO2')
    assert(all(mod(m,2)==(m>0)),'CO2 requires negative even and positive odd m.')
end
[m,ix]=sort(m); nu=nu(ix);
assert(all(diff(nu)>0)&&min(nu)>0,'Check order and units or possible band head.')
X=[ones(n,1),2*m,-m.*(m+1),-4*m.^3];
for k=3:4
    A=X(:,1:k); [Q,R]=qr(A,0); assert(rcond(R)>1e-11,'Ill-conditioned assignments.')
    b=R\(Q'*nu); e=nu-A*b; sse=e'*e;
    C=(sse/(n-k))*(R\(R'\eye(k)));
    t.b=b; t.C=C; t.se=sqrt(diag(C)); t.resid=e; t.sse=sse; t.df=n-k;
    w=zeros(k,1); w(2)=1;
    if strcmp(species,'HX'), w(3)=0.5; end
    t.B=w'*b; t.uB=sqrt(w'*C*w); % Be for HX, B0 for CO2
    if k==3, r.quad=t; else, r.cubic=t; end
end
r.m=m; r.nu=nu; r.index=ix;
if norm(e)<=100*eps(norm(nu))
    r.F=NaN; r.p=NaN; warning('Negligible residual. F test undefined at numerical precision.')
else
    r.F=max(0,(r.quad.sse-sse)/(sse/(n-4)));
    r.p=betainc((n-4)/(n-4+r.F),(n-4)/2,.5);
end
if show
    fprintf('Rows: origin, B0, alpha, Drot. All in cm^-1.\n')
    fprintf('      quadratic          SE          cubic          SE\n')
    fprintf('%15.8g %12.5g %15.8g %12.5g\n',[[r.quad.b;NaN],[r.quad.se;NaN],t.b,t.se]')
    fprintf('F(1,%d) = %.5g, p = %.5g\n',n-4,r.F,r.p)
    figure('Color','w')
    subplot(2,1,1); plot(m,nu,'o',m,X*b,'-'); ylabel('Wavenumber (cm^{-1})')
    subplot(2,1,2); plot(m,r.quad.resid,'s',m,e,'o'); hold on
    plot([min(m) max(m)],[0 0],'k-');legend('Quadratic','Cubic','Location','best')
    xlabel('Signed index m'); ylabel('Residual (cm^{-1})')
end
end

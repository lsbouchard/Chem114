function f=c5fit(t,y,a,b,window,fixed)
% Direct fit on an injection-relative time axis, seconds and mS/cm.
% Supply [kappa0 kappaInf] to hold the endpoints fixed for sensitivity tests.
if nargin<6,fixed=[];end
t=t(:); y=y(:);
assert(numel(t)==numel(y) && all(isfinite([t;y])) && all(diff(t)>0), ...
    'Use finite, paired observations in strictly increasing time order.')
assert(numel(window)==2 && all(isfinite(window)) && window(1)>=0 && ...
    window(2)>window(1),'Window must be [start stop] in seconds after injection.')
if ~isempty(fixed)
    assert(numel(fixed)==2 && all(isfinite(fixed)) && fixed(1)>fixed(2) && fixed(2)>0,...
        'Use [kappa0 kappaInf] with positive decreasing endpoints.')
end
ii=t>=window(1) & t<=window(2); u=t(ii); z=y(ii);
assert(numel(z)>=10 && all(z>0),'Select at least ten positive readings.')
pre=y(t<0); f=struct('ok',false,'k',NaN,'top',NaN,'bottom',NaN, ...
    'pre',median(pre),'t',u,'y',z,'pred',[],'res',[],'rms',NaN,'notes',"");
if median(z(1:4))<=median(z(end-3:end))
    f.notes="No resolved fall. Inspect baseline, units, mixing and hold.";return
end
% Broad search in dimensionless log(k / (1 M^-1 s^-1)). Numerical guard
% limits for this exercise only. Refine the best interior grid minimum.
grid=linspace(log(1e-4),log(10),81);
losses=arrayfun(@trial,grid); [~,j]=min(losses);
if j==1 || j==numel(grid)
    f.notes="No interior minimum. Check span, units and composition.";return
end
[ell,~,flag]=fminbnd(@trial,grid(j-1),grid(j+1),optimset('TolX',1e-10));
[~,ep,pred]=trial(ell); rms=sqrt(mean((pred-z).^2));
if flag<=0 || ep(2)<=0 || ep(1)<=ep(2) || pred(1)-pred(end)<=5*rms
    f.notes="Unresolved decay or unphysical endpoints. Inspect the trace.";return
end
f.k=exp(ell); f.ok=true; f.top=ep(1);f.bottom=ep(2);
f.pred=pred;f.res=z-pred;f.rms=rms;
if isempty(pre) || abs(f.top/f.pre-1)>.05
    f.notes=f.notes+" Check pre-injection data and initial extrapolation.";
end
if (pred(1)-pred(end))<.4*(ep(1)-ep(2))
    f.notes=f.notes+" Short span. Test endpoint sensitivity.";
end
    function [ss,ep,p]=trial(ell)
        q=c5q(u,a,b,exp(ell)); X=[q 1-q];
        if isempty(fixed)
            if rcond(X'*X)<1e-12,ss=Inf;ep=[NaN;NaN];p=NaN(size(z));return;end
            ep=X\z;
        else
            ep=fixed(:);
        end
        p=X*ep; ss=sum((z-p).^2);
    end
end

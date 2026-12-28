function f=c6fit(t,m,window,dims,rho)
% Fit corrected readings in mg. Time from tare in s, dimensions in mm.
% Model m = c + p*(sqrt(u+theta)-sqrt(theta)), u from first retained point.
% theta is profiled. c and p are linear at each theta. k=(B*p)^2/2.
t=t(:);m=m(:);
assert(numel(t)==numel(m) && all(isfinite([t;m])) && isreal([t;m]) && ...
    all(diff(t)>0),'Use finite, increasing times and one signed mass per time.')
assert(numel(window)==2 && all(isfinite(window)) && window(1)>=0 && ...
    window(2)>window(1),'Supply [start stop] in seconds from tare.')
[A,B]=c6area(dims,rho);
keep=t>=window(1)&t<=window(2);t=t(keep);m=m(keep);
assert(numel(t)>=12,'Retain at least 12 points and verify trace duration.')
u=t-t(1);span=u(end);v=u/span; X=[ones(size(v)) v];
sl=X\(m.^2); naive=sl(2)/span*B^2/2;
f=struct('ok',false,'note',"",'k',NaN,'area',A,'B',B,'naive',naive, ...
    't',t,'m',m,'pred',[],'res',[],'theta',NaN,'c',NaN,'p',NaN);
if mean(m(end-3:end))<=mean(m(1:4))
    f.note="No increasing mass. Check zero, units, contact and film loss.";return
end
grid=-16:.5:12; losses=arrayfun(@trial,grid);
[~,j]=min(losses);
if j==numel(grid)
    f.note="No resolved curvature. A longer stable interval may help.";return
end
w=fminbnd(@trial,grid(max(j-1,1)),grid(j+1),optimset('TolX',1e-10));
if trial(-Inf)<=trial(w),w=-Inf;end
[sse,ab,pred]=trial(w);
noise=sqrt(sse/numel(t)); line=X*(X\m);
if ab(2)<=0 || pred(end)-pred(1)<5*noise || ...
   norm(line-pred)<max(3*sqrt(sse/numel(t)),1e-9*norm(m))
    f.note="Shape is poorly resolved. Check mass range and curvature.";return
end
f.p=ab(2)/sqrt(span); f.c=ab(1); f.theta=span*exp(w);
f.k=(B*f.p)^2/2; f.pred=pred;f.res=m-pred; f.ok=true;
if f.theta>5*span,f.note="Weak curvature. Test window and blank sensitivity.";end
if max(abs(f.res))>5*max(noise,eps(max(abs(m))))
    f.note=sprintf('%s Inspect isolated residuals and interruptions.',f.note);
end
    function [ss,params,fit]=trial(logAge)
        q=exp(logAge);
        z=v./(sqrt(v+q)+sqrt(q));z(1)=0;
        Z=[ones(size(v)) z];params=Z\m;fit=Z*params;
        ss=sum((m-fit).^2);
    end
end

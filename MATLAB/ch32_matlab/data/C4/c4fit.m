function z=c4fit(t,E,window,dose,noise)
% Fit E_inf + amplitude * exp(-(t-ts)/tau). Inputs in s, mV and mL.
% noise is the estimated single-reading SD in mV. A zero dose is a blank.
t=t(:); E=E(:);
assert(numel(t)==numel(E) && all(isfinite([t;E])) && all(diff(t)>0),...
    'Supply matching finite columns with increasing timestamps.');
assert(isscalar(dose) && isfinite(dose) && dose>=0 && isscalar(noise) && ...
    isfinite(noise) && noise>0,'Check dose and noise estimate.');
assert(numel(window)==2 && window(1)>=0 && window(1)<window(2) && ...
    t(1)<=window(1) && window(2)<=t(end),'Check time window relative to injection.');
i=t>=window(1) & t<=window(2); t=t(i); E=E(i);
assert(numel(t)>=8,'Too few readings in window.');
z=struct('ok',false,'message','Blank, no kinetic estimate','tau',NaN,...
    'rate',NaN,'logTau',NaN,'t',t,'E',E);
if dose==0, return; end
u=t-t(1); span=u(end); dt=median(diff(t));
lo=log(dt/10); hi=log(10*span);
lt=fminbnd(@loss,lo,hi,optimset('TolX',1e-10,'Display','off'));
tau=exp(lt); [~,b,err]=loss(lt); ex=exp(-u/tau);
z.message='Weak signal, incomplete plateau or poorly resolved time scale';
J=[ones(size(u)) ex b(2)*ex.*u/tau^2];
if abs(b(2))<5*noise || tau<2*dt || span<3*tau || rank(J)<3, return; end
% Local covariance under independent, constant variance noise.
[~,R]=qr(J,0); se2=(err'*err)/(numel(t)-3);
z.cov=se2*(R\(R'\eye(3))); z.seTau=sqrt(z.cov(3,3));
z.ok=true; z.message='Review residuals, plateau, lag and fit window';
z.tau=tau; z.rate=1/tau; z.Einf=b(1); z.amp=b(2); z.residual=err; z.fitted=E-err;
r=(E-b(1))/b(2); j=r>3*noise/abs(b(2)); z.logMask=j;
z.logY=log(r(j)); z.logLine=[NaN NaN];
if nnz(j)>=3
    z.logLine=polyfit(t(j),z.logY,1);
    if z.logLine(1)<0, z.logTau=-1/z.logLine(1); end
end
    function [ss,par,res]=loss(q)
        A=[ones(size(u)) exp(-u/exp(q))]; par=A\E;
        res=E-A*par; ss=res'*res;
    end
end

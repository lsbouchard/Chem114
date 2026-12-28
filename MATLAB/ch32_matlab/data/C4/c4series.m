function out=c4series(P,Einf,tau,cal,stocks,Ka,Kd)
% P columns are ID, VA, Vbase, VB (all mL), start and stop in s.
% cal = [E4 E7] signed mV, stocks = [CA CB] in mol Cr atoms per L.
% Vector or matrix inputs for repeated simulations. One column per draw.
VA=P(:,2); Vn=P(:,3); VB=P(:,4); n=size(P,1);
assert(n>=3 && numel(unique(VB))>=3 && all(VA>0 & Vn>=0 & VB>0) && ...
    all(isfinite(P(:))),'Use at least three distinct positive doses and valid volumes.');
assert(size(Einf,1)==n && isequal(size(Einf),size(tau)) && all(tau(:)>0) && ...
    all(isfinite([tau(:);Einf(:)])),'Check fit results.');
assert(size(cal,2)==2 && all(isfinite(cal(:))) && all(cal(:,1)~=cal(:,2)) && ...
    size(stocks,2)==2 && all(isfinite(stocks(:))) && all(stocks(:)>0) && ...
    isscalar(Ka) && isscalar(Kd) && all(isfinite([Ka Kd])) && Ka>0 && Kd>0,...
    'Check calibration, chromium concentrations and equilibrium constants.');
S=(cal(:,1)-cal(:,2))'/(-3); E7=cal(:,2)';
out.pH=7+(Einf-E7)./S;
CA=stocks(:,1)'; CB=stocks(:,2)';
out.before=CA.*VA./(VA+Vn);
out.C=(CA.*VA+CB.*VB)./(VA+Vn+VB);
out.percent=100*(out.C./out.before-1);
a=1+Ka*10.^out.pH;
out.x=2*out.C./(a+sqrt(a.^2+8*Kd*out.C));
assert(all(isfinite(out.x(:))) && all(out.x(:)>0),'Check signal units and calibration.');
out.y=(a-1).*out.x; out.d=Kd*out.x.^2;
r=1./tau; out.rate=r;
xc=out.x-mean(out.x,1);
assert(all(sum(xc.^2,1)>0),'Distinct equilibrium concentrations needed.');
out.slope=sum(xc.*(r-mean(r,1)),1)./sum(xc.^2,1);
out.kf=out.slope/4; out.kb=mean(r,1)-out.slope.*mean(out.x,1);
out.residual=r-(out.kb+out.x.*out.slope);
out.valid=out.kf>0 & out.kb>0;
out.Kd=out.kf./out.kb; out.Kd(~out.valid)=NaN;
end

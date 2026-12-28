function f=t4fit(z,s)
%T4FIT One dilute series, one active cell and one dry calibration.
% Each row = [solvent_g solute_g active_pF net1_g net2_g net3_g].
% Use a common transfer volume. All capacitances use the same zero and pF.
% No automatic unit detection, range cuts, outlier exclusion or solvent fit.
validateattributes(z,{'double'},{'real','finite','2d','ncols',6});
assert(size(z,1)>=3 && all(all(z(:,[1 2 4:6])>0)),'Check masses and row count.');
for a={'M1','M2','rho1','rho2','V','T','nD','e1'}
    validateattributes(s.(a{1}),{'numeric'},{'real','finite','scalar','positive'});
end
assert(s.T>200 && s.T<400 && s.nD>1 && s.e1>1,'Check kelvin and property inputs.');
for q={s.dry,s.solvent}
    validateattributes(q{1},{'numeric'},{'real','finite','vector','numel',2,'increasing'});
end
validateattributes(s.blank,{'numeric'},{'real','finite','vector'});
assert(isscalar(s.blank) || numel(s.blank)==size(z,1),'Check reference count.');
f.A=s.dry(2)-s.dry(1);
f.solventRatio=(s.solvent(2)-s.solvent(1))/f.A;
f.x=(z(:,2)/s.M2)./(z(:,1)/s.M1+z(:,2)/s.M2);
f.eps=(z(:,3)-s.blank(:))/f.A;
assert(all(f.eps>1) && f.solventRatio>1,'Check capacitance units and blank.');
f.rho=mean(z(:,4:6),2)/s.V;
f.rhoSD=std(z(:,4:6),0,2)/s.V;
mbar=(1-f.x)*s.M1+f.x*s.M2;
f.rhoAdd=mbar./((1-f.x)*s.M1/s.rho1+f.x*s.M2/s.rho2);
f.VE=mbar.*(1./f.rho-1./f.rhoAdd);
[f.a,f.e0,f.eRes,f.aSE]=fitline(f.x,f.eps);
[f.b,f.r0,f.rRes,f.bSE]=fitline(f.x,f.rho);
f.bRange=fitline(f.x,f.rhoAdd);
f.bAdd=s.rho1*s.M2/s.M1*(1-s.rho1/s.rho2);
F=@(u) (u-1)./(u+2);
f.Pdis=F(s.nD^2)*s.M2/s.rho2;
% Molar polarizations are in cm^3/mol. Keep order [measured, additive].
f.P=3*s.M1*f.a/(s.rho1*(s.e1+2)^2) ...
    +F(s.e1)*(s.M2/s.rho1-s.M1*[f.b f.bAdd]/s.rho1^2);
f.Por=f.P-f.Pdis;
assert(all(f.Por>0),'Nonpositive orientation term. Inspect inputs and model.');
f.fraction=f.Por./f.P;
epsilon0=8.8541878128e-12; kB=1.380649e-23; NA=6.02214076e23;
f.muCm=sqrt(9*epsilon0*kB*s.T*f.Por*1e-6/NA);
f.muD=f.muCm/3.33564e-30;
end
function [m,c,r,se]=fitline(x,y)
assert(numel(unique(x))>=3,'Need at least three distinct mole fractions.');
v=[x ones(size(x))]\y;
m=v(1); c=v(2); r=y-(m*x+c);
se=norm(r)/sqrt((numel(x)-2)*sum((x-mean(x)).^2));
end

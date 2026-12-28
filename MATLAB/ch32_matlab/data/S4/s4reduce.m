function r=s4reduce(P,I,m,chiAir)
% One tube, one path. Rows of m in grams: empty, Ni, sample(s), Ni repeat.
% Columns: zero then matched increasing positive current levels (A).
% P: one row per distinct solution, nickel first. See README.txt for units.
% The nickel check uses the same stock, density and temperature.
if nargin<4, chiAir=0; end
I=I(:)'; n=size(P,1);
assert(n>=2 && size(P,2)==7 && isreal(P) && all(isfinite(P(:))) && all(P(:)>0),'Check the seven positive preparation columns.')
assert(isreal(I)&&all(isfinite(I))&&numel(I)>=5&&I(1)==0&&all(diff(I)>0),'Use zero and at least four increasing distinct currents.')
assert(isequal(size(m),[n+2,numel(I)])&&isreal(m)&&all(isfinite(m(:))),'Check run rows and mass columns.')
assert(isscalar(chiAir)&&isreal(chiAir)&&isfinite(chiAir),'Air correction must be a scalar volume susceptibility.')
assert(all(P(:,7)>240 & P(:,7)<360) && all(P(:,2)>=P(:,3)) && all(P(:,5)<=P(:,4)),'Check temperature (K), molar masses and volumes.')
g=9.80665; water=-.720*4*pi*1e-9;
rho=1000*P(:,6)./P(:,5);
c=1e6*P(:,1)./(P(:,2).*P(:,4)); % mol/m^3
dry=c.*P(:,3)/1000; p=dry./rho;
assert(all(p<1) && all(rho>500 & rho<2500),'Check aliquot units, density and anhydrous mass fraction.')
ref=rho(1)*(10030*p(1)/P(1,7)-.720*(1-p(1)))*4*pi*1e-9;
delta=m(:,2:end)-m(:,1);
d=delta(2:end,:)-delta(1,:); % g; ref, samples, repeat
assert(ref>chiAir && all(d(1,:)>0) && all(d(end,:)>0),'Reference failed. Check sign, blank, units and run order.')
K=g*1e-3*d(1,:)/(ref-chiAir);
chi=chiAir+(ref-chiAir)*d(2:end-1,:)./d(1,:);
molar=(chi-water*(rho(2:end)-dry(2:end)))./c(2:end);
r.I=I(2:end); r.rho=rho; r.p=p; r.cM=c/1000; r.ref=ref; r.K=K;
r.delta_mg=delta*1000; r.d_mg=d*1000;
r.checkPercent=100*(d(end,:)./d(1,:)-1);
r.chiV=chi; r.chiM=molar; r.meanM=mean(molar,2);
% Positive signs alone do not justify interpreting an effective moment.
% Use s4moment only after assessing resolution and background.
end

function [X,y,wl,S,group,a] = spectra22
% Each vial has three scans. Numerical concentrations in mM.
rng(114,'twister')
n = 120; wl = 400:3:580;
a = .32*exp(-.5*((wl-466)/13).^2);
b = .26*exp(-.5*((wl-487)/18).^2);
y = .2+1.8*rand(n,1);
z = 2*rand(n,1);
base = .07+.018*randn(n,1);
tilt = .03*randn(n,1);
X0 = y*a+z*b+base+tilt.*((wl-490)/90);
% Structured vial-specific perturbations shared across repeated scans.
P = exp(-.5*((wl-(406:12:574)')./5).^2);
X0 = X0+.025*randn(n,size(P,1))*P;
group = repelem((1:n)',3);
S = X0(group,:)+.004*randn(3*n,numel(wl));
X = (S(1:3:end,:)+S(2:3:end,:)+S(3:3:end,:))/3;
end

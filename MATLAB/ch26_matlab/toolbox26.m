function out = toolbox26(openApp)
% Chapter 26. Compare the same data with three toolbox implementations.
% Run R = toolbox26, or R = toolbox26(true) to open Curve Fitter too.
% Requires Signal Processing, Wavelet and Curve Fitting Toolboxes.
if nargin==0, openApp=false; end
initial = rng; restore = onCleanup(@()rng(initial));
D = signal26;

% A periodic Hann taper. pwelch takes overlap, not the hop size.
w = hann(200,'periodic');
[P,f] = pwelch(D.u-mean(D.u),w,100,200,100);
Pv = pwelch(D.v,w,100,200,100);
delta = [norm(P-D.P,inf) norm(Pv-D.Pv,inf)];
assert(norm(f-D.f,inf)<1e-10 && max(delta)<1e-10)
% Odd lengths test the last positive bin. Hop 49 means overlap 50.
x = D.v; [fo,Po] = spectrum26(x,100,99,49);
[Q,fq] = pwelch(x,hann(99,'periodic'),50,99,100);
assert(norm(fo-fq,inf)<1e-10 && norm(Po-Q,inf)<1e-10)
disp('Maximum PSD discrepancies, centered voltage and differences')
disp(delta)

% Haar pairs tile the trace exactly through all five levels.
% The course function knows sigma. wdenoise estimates it from the data.
z = wdenoise(D.noisy,5,'Wavelet','haar', ...
    'DenoisingMethod','UniversalThreshold','ThresholdRule','Soft', ...
    'NoiseEstimate','LevelIndependent');
Z = [D.x D.noisy D.den z];
pulse = D.a>=.95 & D.a<.97;
rmse = sqrt(mean((Z-D.x).^2));
height = mean(Z(pulse,:))-1;  % excess above the known unit plateau
disp('Truth, noisy, known sigma, estimated noise. Rows: RMSE, pulse height')
disp([rmse;height])
assert(all(isfinite(z)) && rmse(4)<rmse(2))

% Same custom equation, bounds and starting values as the app exercise.
t = D.time; y = real(D.fid);
model = fittype('A*exp(-x/b)+C','independent','x', ...
    'coefficients',{'A','b','C'});
[mdl,gof] = fit(t,y,model,'StartPoint',[4.5 .012 0], ...
    'Lower',[-Inf .001 -Inf],'Upper',[Inf .05 Inf], ...
    'TolFun',1e-12,'TolX',1e-12);
p = [mdl.A;mdl.b;mdl.C];
chi = gof.sse/.11^2;
disp('A (mV), b (ms), C (mV), chi-square')
disp([p(1) 1000*p(2) p(3) chi])
assert(norm(p-D.p(:),inf)<1e-5 && norm(mdl(t)-D.fit,inf)<1e-5)
assert(abs(chi-norm((y-D.fit)/.11)^2)<1e-6 && gof.dfe==204)
out = struct('psdGap',delta,'wave',z,'rmse',rmse,'height',height, ...
    'p',p,'chi',chi,'fitted',mdl(t));
if openApp, curveFitter(t,y); end
end

% Chem 114, Chapter 6. Run one section at a time or run this file.

%% Magnitude and Monte Carlo error
rng(114,'twister')
M = 100000;
Z = randn(M,2);
R = hypot(Z(:,1),Z(:,2));
R6 = hypot(6 + Z(:,1),Z(:,2));
r = sort(R);
limits = r([ceil(0.025*M), ceil(0.975*M)]);
summary = [mean(R), std(R), mean(R6), std(R6)];
disp(summary)
disp(limits')
mcse = std(R)/sqrt(M);
disp(mcse)
assert(abs(std(R)-sqrt((4-pi)/2)) < 0.01)
assert(abs(mean(R)-sqrt(pi/2)) < 0.01)
% To regenerate the bars in the magnitude figure, save these counts,
% summary and limits as magnitude.mat in ch3_figures, then run draw.py.
countsA = histcounts(R,linspace(0,4.8,49));
countsB = histcounts(R6,linspace(2,10,57));

%% Correlated inputs in a diffusion measurement
rng(114,'twister')
M = 100000;
Z = randn(M,2);
s1 = sqrt(log1p(0.01^2));
s2 = sqrt(log1p(0.03^2));
for rho = [0.60,-0.60]
    h = log1p(rho*0.01*0.03)/(s1*s2);
    W = h*Z(:,1) + sqrt(1-h^2)*Z(:,2);
    L = 10e-6*exp(s1*Z(:,1)-s1^2/2);
    T = 2.5e-3*exp(s2*W-s2^2/2);
    D = L.^2./(4*pi^2*T);
    disp([rho, mean(D), std(D), std(D)/mean(D)])
end

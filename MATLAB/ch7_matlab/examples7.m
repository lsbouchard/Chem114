% Chapter 7. Two models for the same five photon delays.
t = [.2 .5 1.1 2 6.2];
tau = mean(t); lambda = 1/tau;
tau2 = sqrt(mean(t.^2)/2);
disp([tau lambda tau2])
assert(abs(tau-2)<1e-12 && abs(tau2^2-4.394)<1e-12)

%% Gamma shape and rate for Problem 106
t = [.2 .5 1.1 2 6.2];
c = mean(log(mean(t)./t));
a = fzero(@(a) log(a)-psi(a)-c,[0.01 100]);
rate = a/mean(t);
disp([a rate])

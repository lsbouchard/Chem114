% Chapter 5. Averaging a signal with shared drift, in mV.
n = [1 4 16 64];
sdRead = 2; sdDrift = 0.5;
same = sqrt(sdDrift^2 + sdRead^2./n);
fresh = sqrt((sdDrift^2 + sdRead^2)./n);
disp([n' same' fresh'])
assert(abs(same(3)-sqrt(0.5)) < 1e-12 && same(4)>0.5)

%% Diffusion. One coordinate, distance in micrometers, time in s.
D = 0.20; t = [0 1 4 9];
disp([t' sqrt(2*D*t)'])

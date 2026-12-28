function [t,y,s] = decay26
% Same realization as Chapter 19. Time in s, detector output in mV.
rng(114,'twister')
t = linspace(0,10,100)';
s = 30*ones(size(t));
y = 500*exp(-t/2)+40+s.*randn(size(t));
end

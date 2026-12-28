% Each column is a separate laboratory. Units are mV.
rng(114,'twister'); B = 10000; n = 5; s = .20; z = 1.96;
m0 = 5.20; d0 = .10; v = 1/(1/d0^2+n/s^2);
rates = zeros(2,5);
for j = 1:2
    mu = 5*ones(1,B);                 % same source
    if j==2, mu = m0+d0*randn(1,B); end  % fresh sources
    xb = mu + s*mean(randn(n,B),1);
    next = mu + s*randn(1,B);
    m = v*(m0/d0^2+n*xb/s^2);
    hit = [abs(xb-mu) <= z*s/sqrt(n)
           abs(m-mu) <= z*sqrt(v)
           abs(xb-next) <= z*s*sqrt(1+1/n)
           abs(m-next) <= z*sqrt(s^2+v)
           abs(xb-next) <= z*s/sqrt(n)];
    rates(j,:) = mean(hit,2)';
end
disp('Fixed source, then prior draws. Columns follow the text.')
disp(rates)

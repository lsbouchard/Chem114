d=station114('S7');
A=-log10(d.R);
u=d.rel*sqrt(2*(1-d.rho))/log(10);
disp([A u])

d=station114('S7');
k=1./d.tau; s=d.u./d.tau.^2;
u=sqrt(sum(s.^2)-2*d.corr*prod(s));
disp([k(1)-k(2) u])

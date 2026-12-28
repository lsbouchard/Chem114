function p = qtail13(q,g,nu)
if q==0, p = 1; return, end
S = @(z) 0.5*erfc(z/sqrt(2));
phi = @(z) exp(-z.^2/2)/sqrt(2*pi);
chi = @(r) exp((1-nu/2)*log(2)-gammaln(nu/2) + ...
    (nu-1)*log(r)-r.^2/2);
gap = @(z,r) S(z)-S(z+q*r/sqrt(nu));
f = @(z,r) g*phi(z).*chi(r).* ...
    (S(z).^(g-1)-gap(z,r).^(g-1));
b = sqrt(nu);
p = integral2(f,-10,10,max(0,b-10),b+10, ...
    'AbsTol',1e-10,'RelTol',1e-8);
p = max(0,min(1,p));
end

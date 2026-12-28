function q=c5q(t,a,b,k)
% Fraction of the limiting reagent left at t (s) for positive molar a,b.
validateattributes(t,{'numeric'},{'real','finite','nonnegative','nonempty'})
for v={a,b,k}
    validateattributes(v{1},{'numeric'},{'scalar','real','finite','positive'})
end
d=abs(a-b);
if d==0
    q=1./(1+a*k*t);
else
    q=1./(1+(max(a,b)/d)*expm1(d*k*t));
end
end

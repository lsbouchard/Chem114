V = [2 1.75 1.5 1.25 1]; p = [50 57 67 80 100];
W = -trapz(V,p);
h = -diff(V); w = ([h 0]+[0 h])/2;
u = hypot(norm(w),2*sum(w));
disp([W u])
assert(abs(W-w*p')<1e-10 && abs(W-69.75)<1e-10)
assert(abs(W-trapz(flip(V),flip(p)))<1e-10)
assert(abs(u-sqrt(4.21875))<1e-10)

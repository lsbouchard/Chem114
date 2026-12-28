d=station114('S8');
H=[.5 .5;-1 1]; V=H*d.centerCov*H';
disp(1000*sqrt(diag(V)))

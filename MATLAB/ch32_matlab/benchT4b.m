d=station114('T4');
x=d.f.x; y=d.f.eps; X=[ones(numel(x),1) x(:)];
disp(X\[y(:) y(:)-1/64 y(:)*64/65])

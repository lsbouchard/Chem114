d=station114('T4');
x=d.f.x; w=(x-mean(x))/sum((x-mean(x)).^2);
disp([w'*d.f.eps(:) w'*d.f.rho(:)])

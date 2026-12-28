d=station114('C4');
% Conditional estimates from the same eight simulated series.
disp([d.r.kf d.r.kb d.r.Kd;d.joint d.joint(1)/d.joint(2)])
disp([d.r.x*1000 d.r.rate d.r.residual])
assert(abs(d.r.Kd-47.97)<.02)
assert(abs(d.joint(1)-2.932)<.01)


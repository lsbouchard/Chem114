function verify_labs
% Run from the extracted Chem114_MATLAB folder. Base MATLAB.
root=fileparts(mfilename('fullpath'));
previous=path; restore=onCleanup(@()path(previous));
for j=[26 27 29 30 31]
    addpath(fullfile(root,sprintf('ch%d_matlab',j)));
end
a=acquire26(false); assert(abs(a.bandwidth-6.25032)<.0001)
r=recover27(false); assert(abs(r.se-.044721)<.0001)
d=coverage27(10000,false);
assert(all(abs(d.tab(:,4)-[.95;.51;.95])<.035))
s=sample29(false); assert(s.err(4)<s.err(1))
e=ensemble30(false); assert(abs(e.right-.5)<.12)
k=kinetics31(false); assert(abs(k.est(2)-.20)<.015)
f=infer31(false); assert(all(isfinite(f.tab(:))))
disp('Signals and Monte Carlo checks passed.')
end

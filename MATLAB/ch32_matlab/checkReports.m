function checkReports
% Tests on the supplied examples only. No toolbox is required.
chainC4; intervalC4; scaleS8; zerosT9
predictS6; branchCV; componentsS3; isotopeS2; matchT10; compareS8
a=station114('C4'); assert(abs(a.f.tau-8.396)<.002)
a=station114('C5'); b=polyfit(1000./a.T,log(a.rate),1);
assert(abs(-8.314*b(1)-48.03)<.03)
a=station114('C6'); assert(abs(a.naive(3)/a.k(3)-.7012)<.0003)
a=station114('CV');assert(abs(a.p.Pc_uA-26.0326)<.001 && abs(a.g.D-7e-6)<1e-10)
a=station114('S2');assert(abs(a.cubic.B-10.59263)<.00001 && a.F>3500)
a=station114('S3');assert(abs(a.fit(3)-1.3981)<.0001)
a=station114('S4');assert(abs(a.mu-5.903)<.001)
a=station114('S6'); assert(abs(a.area.kq/1e9-9.159)<.002)
a=station114('S7');
assert(abs(-log10(a.R)+.00860017)<1e-7)
r=diff(a.y); assert(abs(-a.h/log(r(2)/r(1))-.72134752)<1e-7)
s=a.u./a.tau.^2; assert(abs(sum(s.^2)-2*a.corr*prod(s)-.0048)<1e-10)
a=station114('S8'); H=[.5 .5;-1 1];
assert(norm(a.pairCov-H*a.centerCov*H')<1e-9)
a=station114('T4'); assert(max(abs(a.mu(:,1)-[1.510;2.485;1.630]))<.001)
a=station114('T9'); assert(abs(diff(a.zero)+.1548)<.0002)
a=station114('T10'); v=a.v; w=v(2:end,:).*v(1:end-1,:);
D=(mean(v(:).^2)+2*mean(w(:)))/(2*a.dt);assert(abs(D-a.D)<.012)
disp('Report and station checks passed.')
end

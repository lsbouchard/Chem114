d=station114('T9'); z=d.zero;
span=2.87-1.01; reference=.0629*span;
disp([z diff(z) reference abs(diff(z))/span])
assert(abs(diff(z))>reference)
p=d.points; H=[ones(8,1) p(:,1)];
b=H\p(:,2); e=p(:,2)-H*b;
R=chol(H'*H); C=(R\(R'\eye(2)))*(e'*e/6);
disp([b' sqrt(C(2,2))])
assert(abs(b(2)-1.1529)<.001)


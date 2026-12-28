d=station114('S3');
D=d.P(:,1); I=d.P(:,2); b=D+I+1/d.fit(3);
x=2*D.*I./(b+sqrt(b.^2-4*D.*I)); disp(max(0,x\d.s))

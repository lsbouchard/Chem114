d=station114('T9');
p=d.points; X=[ones(8,1) p(:,1)]; b=X\p(:,2);
e=p(:,2)-X*b; disp([b' norm(e)/sqrt(6)])

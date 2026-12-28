d=station114('T10');
X=d.X; u=X(7:end,:)-X(1:end-6,:);
a=u(1:end-1,:); b=u(2:end,:); disp(corrcoef(a(:),b(:)))

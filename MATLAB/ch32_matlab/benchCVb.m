d=station114('CV');
x=sqrt(d.rate(:,1)/1000); H=[ones(size(x)) x];
b=H\d.rate(:,2:3); disp((b(2,2)/b(2,1))^2)

function f=cvline(x,y)
%CVLINE Ordinary least squares, free intercept, conditional slope SE.
x=x(:); y=y(:);
assert(numel(x)==numel(y) && numel(unique(x))>=3,'Need three distinct x values.');
b=[x ones(size(x))]\y;
f.slope=b(1);
f.intercept=b(2);
f.residual=y-b(1)*x-b(2);
f.slopeSE=norm(f.residual)/sqrt((numel(x)-2)*sum((x-mean(x)).^2));
end

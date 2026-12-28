function r=s8line(x,y)
% One independent estimate per row. Free intercept at the mean x.
% Equal-variance ordinary least squares. No uncertainty in x included.
x=x(:); y=y(:); n=numel(x);
assert(numel(y)==n && n>=3 && all(isfinite([x;y])) && max(x)>min(x),'Check inputs.');
X=[ones(n,1),x-mean(x)]; b=X\y; e=y-X*b;
r.x0=mean(x); r.intercept=b(1); r.slope=b(2); r.residual=e;
r.se=sqrt((e'*e)/(n-2)/sum((x-r.x0).^2));
end

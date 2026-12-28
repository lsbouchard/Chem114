function [x,cost,path] = poll19(f,x,lo,hi,h,tol)
% Full coordinate poll, positive directions first. Includes the initial row.
d = numel(x); dirs = [eye(d);-eye(d)];
cost = f(x); path = [x cost];
while h>tol
    X = x+h*dirs;
    X = X(all(X>=lo & X<=hi,2),:);
    if isempty(X), h = h/2; continue, end
    [trial,i] = min(f(X));
    if trial < cost
        x = X(i,:); cost = trial; path(end+1,:) = [x cost];
    else
        h = h/2;
    end
end
end

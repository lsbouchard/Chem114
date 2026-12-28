function [pred,b,b0] = ridge21(X,y,Z,lambda)
% Center within the fitting set. Objective: SSE + lambda*||b||^2.
mx = mean(X,1); my = mean(y); p = size(X,2);
b = [X-mx;sqrt(lambda)*eye(p)]\[y-my;zeros(p,1)];
b0 = my-mx*b;
pred = b0+Z*b;
end

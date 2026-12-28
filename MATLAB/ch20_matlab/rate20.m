function [b,q,V,H,J,e] = rate20(t,y,s)
% Profile the rate on [0.1,2] s^-1. One column per input.
t = t(:); y = y(:);
X = @(k) [exp(-k*t) ones(size(t))];
Q = @(k) norm((y-X(k)*(X(k)\y))/s)^2;
grid = linspace(.1,2,101);
v = arrayfun(Q,grid);
idx = find(v(2:end-1)<=v(1:end-2) & v(2:end-1)<v(3:end))+1;
tab = [grid(1) v(1); grid(end) v(end)];
for j = idx(:)'
    [z,w] = fminbnd(Q,grid(j-1),grid(j+1),optimset('TolX',1e-11));
    tab(end+1,:) = [z w];
end
[q,i] = min(tab(:,2)); k = tab(i,1);
ac = X(k)\y; b = [ac(1);k;ac(2)];
e = y-X(k)*ac;
a = exp(-k*t);
J = [-a b(1)*t.*a -ones(size(t))]/s;
[~,T] = qr(J,0);
if rcond(T)<1e-10, error('Check rank and units'), end
W = T\eye(3); V = W*W';
H = J'*J;
H(1,2) = H(1,2)+e'*(t.*a)/s^2;
H(2,1) = H(1,2);
H(2,2) = H(2,2)-b(1)*e'*(t.^2.*a)/s^2;
end

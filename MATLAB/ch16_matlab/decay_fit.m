% Chem 114, Chapter 16. Time in s, voltage in mV.
t = [0 .5 1 1.5 2 3 4 6 8]';
y = [1.310 .975 .772 .566 .481 .283 .222 .127 .120]';
s = .015;
r = @(b) (y-b(1)*exp(-b(2)*t)-b(3))/s;
J = @(b) [-exp(-b(2)*t), b(1)*t.*exp(-b(2)*t), ...
          -ones(size(t))]/s;
b = [1;.4;.15]; mu = .1; trial = 0;
while trial < 100
    R = r(b); M = J(b);
    D = diag(vecnorm(M));
    if any(diag(D)==0), error('Zero sensitivity'), end
    if norm(D\(M'*R),inf) < 1e-7, break, end
    h = [M;sqrt(mu)*D]\[-R;zeros(3,1)];
    pred = -2*R'*(M*h) - norm(M*h)^2;
    rho = -Inf;
    if pred > 0 && b(2)+h(2) > 0
        rho = (R'*R - norm(r(b+h))^2)/pred;
    end
    if rho > .1, b = b+h; end
    if rho < .25
        mu = 4*mu;
    elseif rho > .75
        mu = mu/2;
    end
    trial = trial+1;
end
if trial==100, error('Check convergence'), end
[~,T] = qr(J(b),0);
if rcond(T)<1e-10, error('Inspect rank and units'), end
Tinv = T\eye(3); V = Tinv*Tinv';
disp([b sqrt(diag(V))])
disp([trial norm(r(b))^2 log(2)/b(2)])

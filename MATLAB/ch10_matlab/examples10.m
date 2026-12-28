% Chem 114, Chapter 10. Run one section at a time or run this file.

%% Calibration with unequal uncertainties
x = (0:4)';  y = [.14; 1.03; 2.11; 3.18; 4.85];
sd = [.05; .05; .10; .10; .60];
D = [ones(size(x)), x];  C = diag(sd);
[U,R] = qr(C\D,0);
b = R\(U'*(C\y));
K = R\eye(2);  V = K*K';
se = sqrt(diag(V));
z = C\(y-D*b);
q = z'*z;
disp([b' se' q]);disp(V)

%% Deming regression
x = (1:5)';  y = [1;3;2;5;4];  lambda = 1;
u = x-mean(x);  v = y-mean(y);
sxy = u'*v;  d = v'*v-lambda*(u'*u);
assert(sxy ~= 0)  % handle the zero case separately
h = hypot(d,2*sqrt(lambda)*sxy);
if d < 0
    slope = 2*lambda*sxy/(h-d);
else
    slope = (d+h)/(2*sxy);
end
intercept = mean(y)-slope*mean(x);
disp([intercept slope])

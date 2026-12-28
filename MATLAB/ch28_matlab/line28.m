function out = line28
rng(114,'twister')
x = linspace(0,1,10000)';
y = 10+5*x+randn(size(x));
xc = x-mean(x);
b1 = (xc'*(y-mean(y)))/(xc'*xc);
b0 = mean(y)-b1*mean(x);
X = [ones(size(x)) x];
assert(norm([b0;b1]-X\y)<1e-10)
disp('Problem 204'); disp([b0 b1])
t = linspace(0,10,100)';
s = 5+t; y = 2+20*t+s.*randn(size(t));
X = [ones(size(t)) t]; D = X./s;
beta = D\(y./s);
J = -D; H = J'*J;
assert(norm(H-H')<1e-12)
p = [3;30]; r = (y-X*p)./s;
assert(norm(p+J\(-r)-beta)<1e-10)
eta = 1.8/max(eig(H));
path = zeros(201,3);
for j = 1:201
    r = (y-X*p)./s;
    path(j,:) = [p' r'*r];
    if j<=200, p = p-eta*(J'*r); end
end
assert(all(diff(path(:,3))<=1e-10))
f = @(p) deal((y-X*p)./s,J);
[bl,L,I] = solve28(f,[3;30],'lm',-inf(2,1),inf(2,1));
assert(norm(bl-beta)<1e-4 && strcmp(I.status,'converged'))
disp('Line, chi2, step bound, step, last pair'); disp([beta' norm((y-X*beta)./s)^2 2/max(eig(H)) eta p'])
j = (1:100)'; z = (j-50.5)/50;
Y = 10*j+60*randn(size(j))+[zeros(100,1) .1*j.^2 50*sin(.2*j)];
fit1 = zeros(size(Y)); fit2 = fit1; fit7 = fit1;
for i = 1:3
    fit1(:,i) = polyval(polyfit(z,Y(:,i),1),z);
    fit2(:,i) = polyval(polyfit(z,Y(:,i),2),z);
    fit7(:,i) = polyval(polyfit(z,Y(:,i),7),z);
end
disp('RSS by degree 1,2,7'); disp([sum((Y-fit1).^2);sum((Y-fit2).^2);sum((Y-fit7).^2)])
out = struct('x',t,'y',y,'s',s,'beta',beta,'path',path,'z',j,...
    'Y',Y,'line',fit1,'quad',fit2,'poly',fit7);
end

% Problems 197, 198 and 200. Run from ch19_matlab.
format long g
banana = @(X) (1-X(:,1)).^2+100*(X(:,2)-X(:,1).^2).^2;
[z,B] = search19('ga',banana,[-3 -3],[3 3],5050,1);
[zr,fr] = fminsearch(@(a)banana(a(:)'),z,optimset('TolX',1e-10));
assert(all(abs(zr)<=3)); disp([z B(end)]); disp([zr fr])
fa = @(X) X(:,1).*sin(5*sin(X(:,2)))-X(:,2).*sin(5*sin(X(:,1)));
fb = @(X) -abs(sin(X(:,1)).*cos(X(:,2))).*exp(.5*abs(1-sqrt(sum(abs(X),2))));
fun = {fa,fb}; lim = [pi/2 10];
for j = 1:2
    L = lim(j); f = fun{j}; hi = [L L];
    [z,B] = search19('ga',f,-hi,hi,5050,1);
    if j==1, z = sin(z); end
    disp('GA'); disp([z B(end)])
    % Levenberg restarts in smooth neighborhoods, with a poll as a check.
    rng(114,'twister'); starts = (2*rand(40,2)-1)*L;
    sol = nan(40,3);
    for i = 1:40
        [p,c,ok] = local19(@(u)f(u'),starts(i,:)',L,j);
        if ok, sol(i,:) = [p' c]; end
    end
    good = sortrows(sol(isfinite(sol(:,3)),:),3);
    z = good(1,1:2);
    [q,d] = poll19(f,z,-hi,hi,L/100,1e-8);
    if j==1, z = sin(z); q = sin(q); end
    disp('Local'); disp([z good(1,3) size(good,1)]); disp([q d])
end
rng(114,'twister')
t = linspace(0,10,100);
y = 500*exp(-t/2)+40+30*randn(size(t));
model = @(P) P(:,1).*exp(-t./P(:,2))+P(:,3);
loss = @(P) sum(((y-model(P))/30).^2,2);
lo = [0 .2 -100]; hi = [1000 10 200];
[z,B] = search19('ga',loss,lo,hi,5050,1);
D = @(b) [exp(-t'/b) ones(100,1)];
Q = @(b) norm((y'-D(b)*(D(b)\y'))/30)^2;
b = fminbnd(Q,.2,10,optimset('TolX',1e-10));
ac = D(b)\y'; P = [ac(1) b ac(2)];
assert(all(P>=lo & P<=hi))
disp('Decay'); disp([z B(end)]); disp([P loss(P)])
figure; plot(t,y,'o',t,model(z),'--',t,model(P),'-')
legend('Data','GA','Profile'); xlabel('Time'); ylabel('Signal')

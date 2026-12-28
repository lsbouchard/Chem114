% Chem 114. Frequency ambiguity, surrogate search and bounded local searches.
format long g
t = (0:11)';
y = [1.03 .62 -.49 -.44 .54 1.03 .20 -.63 -.08 .94 .77 -.40]';
[T,Q] = frequency18(t,y);
[W,R] = frequency18([t;.5],[y;1.02]);
disp('Frequency candidates'); disp(T(1:4,:)); disp(W(1:4,:))
assert(abs(T(1,2)-T(2,2))<1e-8 && abs(W(1,1)-.219032)<1e-6)
% Problems 175 and 176
h = @(x) 4*sin(2*x)+5*log(2*x.^2)-1000+x.^2.*exp(5*x);
root = fzero(h,[1 2]);
u = fzero(@(x) cos(2*x)-x*sin(2*x),[32*pi 32*pi+.05]);
v = 63*pi/2;
line = [ones(5,1) [95;85;80;70;60]]\[85;95;70;65;70];
disp([root u v u^2*cos(2*u)*cos(2*v)]); disp(line)
% Problems 177 to 180
p = @(X) (X(:,1)-3).^2+(X(:,2)+2).^2;
[~,val,path] = poll18(p,[0 0],[-5 -5],[5 5],1,1e-6);
assert(val==0); disp(path)
figure; plot(path(:,1),path(:,2),'o-'); axis equal
xlabel('x'); ylabel('y')
f = @(X) sin(X(:,1)).*cos(X(:,2))+sum(X.^2,2)/100;
% Gaussian kernel interpolant with a small ridge. Candidate spacing 0.05.
[x,y] = meshgrid(-2:.05:2);
pool = [x(:) y(:)];
for explore = 0:1
S = [-2 -2;-2 2;2 -2;2 2;0 0];
Y = f(S);
d2 = @(X,Z) (X(:,1)-Z(:,1)').^2+(X(:,2)-Z(:,2)').^2;
for n = 5:29
    D = d2(pool,S);
    K = exp(-d2(S,S)/2);
    weights = (K+1e-8*eye(n))\Y;
    pred = exp(-D/2)*weights;
    distance = sqrt(min(D,[],2));
    score = pred-.2*distance;
    if explore && mod(n-4,4)==0, score = -distance; end
    score(distance<1e-9) = Inf;
    [~,i] = min(score);
    S(end+1,:) = pool(i,:); Y(end+1) = f(pool(i,:));
end
[fmin,i] = min(Y); disp('Surrogate');disp([S(i,:) fmin])
if ~explore, S0 = S; Y0 = Y; end
end
assert(fmin<-.975)
himmel = @(X) (X(:,1).^2+X(:,2)-11).^2+(X(:,1)+X(:,2).^2-7).^2;
starts = [-4 -4;-4 4;4 -3;4 4]; paths = cell(4,1);
for j = 1:4
    [z,c,paths{j}] = poll18(himmel,starts(j,:),[-5 -5],[5 5],.5,1e-9);
    disp([z c])
end
egg = @(X) -(X(:,2)+47).*sin(sqrt(abs(X(:,1)/2+X(:,2)+47))) ...
    -X(:,1).*sin(sqrt(abs(X(:,1)-X(:,2)-47)));
[x,y] = meshgrid(-512:16:512);
Z = [x(:) y(:)]; [~,order] = sort(egg(Z));
keep = zeros(0,2); results = [];
for j = order'
    if any(sum((keep-Z(j,:)).^2,2)<64^2), continue, end
    keep(end+1,:) = Z(j,:);
    [z,c] = poll18(egg,Z(j,:),[-512 -512],[512 512],8,1e-6);
    results(end+1,:) = [z c];
    if size(keep,1)==12, break, end
end
disp('Egg'); disp(sortrows(results,3))
assert(min(results(:,3))<-959)

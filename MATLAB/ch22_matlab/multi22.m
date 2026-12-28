S = [80 15 5;65 25 10;45 40 15;40 50 10;45 20 35;
     20 70 10;15 55 30;40 35 25;10 25 65;35 25 40;45 15 40]/100;
y = [1 1 1 1 1 2 2 2 3 3 3]';
[~,label] = max(S,[],2);
C = accumarray([y label],1,[3 3]);
n = sum(C,2); m = sum(C,1)'; t = diag(C);
prec = t./m; rec = t./n; F = 2*t./(n+m);
acc = sum(t)/sum(n);
disp(C), disp([prec rec F])
disp([acc mean(rec) mean(F) n'*F/sum(n)])

A = zeros(3,1); B = zeros(3);
win = @(u,v) mean((u>v')+0.5*(u==v'),'all');
H = y==(1:3);
for c = 1:3
    u = S(y==c,c);
    A(c) = win(u,S(y~=c,c));
    for j = find((1:3)~=c)
        B(c,j) = win(u,S(y==j,c));
    end
    if exist('perfcurve','file') && license('test','Statistics_Toolbox')
        [~,~,~,at] = perfcurve(y==c,S(:,c),true);
        assert(abs(at-A(c))<1e-12)
    end
end
micro = win(S(H),S(~H));
disp(A'), disp([mean(A) n'*A/sum(n) micro sum(B,'all')/6])

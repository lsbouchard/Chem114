% Chapter 19. Base MATLAB. Run from the ch19_matlab folder.
format short g
r = @(X) sum(X.^2+20*sin(pi*X).^2,2);
a = @(X) -20*expm1(-.2*sqrt(mean(X.^2,2))) ...
         -exp(1)*expm1(mean(cos(2*pi*X),2)-1);
b = @(X) (1-X(:,1)).^2+100*(X(:,2)-X(:,1).^2).^2;
solver = {'pso','sa','ga'};
hi = [5 5]; N = 5050; seeds = 1:20;
ack = zeros(N,20,3); ras = ack;
for i = 1:3
    for j = seeds
        [~,ack(:,j,i)] = search19(solver{i},a,-hi,hi,N,j);
        [z,ras(:,j,i),H] = search19(solver{i},r,-hi,hi,N,j);
        if j==1
            disp(solver{i}); disp([z ras(end,j,i)])
            if i==1, swarm = H; elseif i==2, chain = H; end
        end
    end
end
for D = {ack,ras}
    Y = D{1};
    for i = 1:3
        W = Y(:,:,i); last = sort(W(end,:));
        disp([last([5 10 11 16]) median(last) sum(last<=.01)])
    end
end
[zs,bs,hs] = search19('sa',r,-hi,hi,1001,1,[100 .95 -.1]);
disp('1000 proposals'); disp([zs bs(end) hs(end,end)])
% Vary one setting per row relative to the baseline. Equal budgets.
tune = {[50 .7 1.5 1.5;50 .9 1.5 1.5;50 .7 2 1.5;50 .7 1.5 2], ...
        [100 .95 -.1;50 .95 -.1;100 .99 -.1;100 .95 -.2], ...
        [50 .8 .01;100 .8 .01;50 .9 .01;50 .8 .05]};
sens = zeros(3000,10,4,3);
for i = 1:3
    for k = 1:4
        for j = 1:10
            [~,sens(:,j,k,i)] = search19(solver{i},b,[-2 -2],[2 2],3000,j,tune{i}(k,:));
        end
    end
    disp(solver{i}); disp(squeeze(median(sens(end,:,:,i),2))')
end
x = (1:5)'; y = [2.1 4.9 9 16.2 25.3]';
X = [x.^2 x ones(5,1)]; ref = X\y;
rss = @(P) sum((P*X'-y').^2,2);
disp('quadratic'); disp([ref' rss(ref')])
quad = zeros(3,4);
for i = 1:3
    [z,B] = search19(solver{i},rss,-10*ones(1,3),10*ones(1,3),5050,1);
    quad(i,:) = [z B(end)];
end
disp(quad)
[zb,B] = search19('ga',b,[-3 -3],[3 3],5050,1);
disp('banana'); disp([zb B(end)])
assert(all(diff(ack,1,1)<=0,'all') && all(diff(ras,1,1)<=0,'all'))
assert(all(quad(:,4)>=rss(ref')-1e-12))
% Inspect convergence and fits.
figure
tiledlayout(2,2)
for D = {ack,ras}
    nexttile
    semilogy(max(squeeze(median(D{1},2)),1e-15))
    xlabel('Evaluations'); ylabel('Median record'); legend(solver)
end
nexttile
plot(x,y,'ko'); hold on
xx = linspace(1,5);
for i = 1:3, plot(xx,polyval(quad(i,1:3),xx)); end
plot(xx,polyval(ref,xx),'k--')
legend('Data','PSO','SA','GA','Least squares')
nexttile
plot(1:150,chain(1:150,4),1:150,ras(1:150,1,2))
legend('Current','Record'); xlabel('Evaluations')
figure
tiledlayout(1,3)
for i = 1:3
    nexttile
    semilogy(max(squeeze(median(sens(:,:,:,i),2)),1e-15))
    title(solver{i}); xlabel('Evaluations'); legend('1','2','3','4')
end

function out = explore28
% Exercise 209. Match the Chapter 19 search budget and seeds.
ras = @(x) sum(x.^2+20*sin(pi*x).^2,2);
starts = [3.6 -3.8;.2 .3;.45 .45;.6 0];
traces = zeros(81,2,4);
for j = 1:4
    x = starts(j,:); traces(1,:,j) = x;
    for k = 1:80
        x = x-.002*(2*x+20*pi*sin(2*pi*x));
        traces(k+1,:,j) = x;
    end
    disp([starts(j,:) x ras(x)])
end
B = zeros(5050,20,2);
for j = 1:20
    [~,B(:,j,1),H] = search28('sa',ras,[-5 -5],[5 5],5050,j);
    [~,B(:,j,2)] = search28('ga',ras,[-5 -5],[5 5],5050,j);
    if j==1, sa = H; end
end
disp(squeeze(sum(B(end,:,:)<=.01,2)))
disp(squeeze(median(B(end,:,:),2)))
assert(all(diff(B,1,1)<=0,'all'))
% Stationarity is insufficient. Newton's method on the gradient.
x = [.48;1.1];
for k = 1:8
    g = 2*x+20*pi*sin(2*pi*x);
    H = diag(2+40*pi^2*cos(2*pi*x));
    x = x-H\g;
end
disp([x 2+40*pi^2*cos(2*pi*x)])
% Search the exponential with the same bounds as in Chapter 19.
[t,y,s] = decay28;
loss = @(P) sum(((y'-P(:,1).*exp(-t'./P(:,2))-P(:,3))./s').^2,2);
[ga,Bg] = search28('ga',loss,[0 .2 -100],[1000 10 200],5050,1);
[anneal,Ba] = search28('sa',loss,[0 .2 -100],[1000 10 200],5050,1,[50 .998 .04]);
disp([ga Bg(end);anneal Ba(end)])
% Scale the SA proposals by using coordinates in the unit cube.
scale = @(U) [0 .2 -100]+U.*[1000 9.8 300];
[normalized,Bn] = search28('sa',@(U) loss(scale(U)),zeros(1,3),ones(1,3),5050,1,[50 .998 .04]);
disp([scale(normalized) Bn(end)])
% A recovery signal with one deliberately corrupted point.
rng(114,'twister')
recovery = 50*(1-2*exp(-.5*t))+10*randn(size(t));
recovery(5) = recovery(5)+200;
res = @(P) P(:,1).*(1-P(:,2).*exp(-P(:,3).*t'))-recovery';
L1 = @(P) sum(abs(res(P)),2);
L2 = @(P) sum(res(P).^2,2);
p1 = search28('ga',L1,[0 0 .05],[100 4 2],5050,1);
p2 = search28('ga',L2,[0 0 .05],[100 4 2],5050,1);
disp([[p1;p2] L1([p1;p2]) L2([p1;p2])])
% Find a minimum of a bounded, composite sinusoidal function.
multi = @(x) sin(.01*pi*x)+.25*sin(.05*pi*x)+.15*sin(.12*pi*x);
[u,rec] = search28('sa',multi,60,160,600,1,[1 .99 5]);
disp('One-dimensional SA, best setting and value'); disp([u rec(end)])
out = struct('traces',traces,'records',B,'sa',sa,'Bg',Bg,'Ba',Ba,...
    'Bn',Bn,'recovery',recovery,'p1',p1,'p2',p2);
end

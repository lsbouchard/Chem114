function plots28(A,B,E,G,H)
figure('Name','Decay and numerical convergence')
tiledlayout(2,2)
p = B.p; m = p(1)*exp(-B.t/p(2))+p(3);
nexttile; plot(B.t,B.y,'o',B.t,m); xlabel('Time (s)'); ylabel('mV')
nexttile; plot(B.t,(B.y-m)./B.s,'o'); yline(0)
xlabel('Time (s)'); ylabel('Scaled residual')
nexttile; hold on
for j = 1:5
    L = B.paths{j};
    plot(0:size(L,1)-1,max(L(:,4)-B.q,1e-12))
end
set(gca,'YScale','log'); legend('SD','Newton','GN','Lev','LM')
xlabel('Accepted step'); ylabel('Excess chi-square')
nexttile; plot(B.grid,B.profile-B.q); yline(3.841459)
xlabel('Lifetime (s)'); ylabel('Profile increase')
figure('Name','Residuals and roots')
tiledlayout(2,3)
nexttile; plot(A.z,A.Y-A.line,'.'); yline(0)
xlabel('Setting'); ylabel('Line residual')
nexttile; fplot(@(x) x.^3-9*x.^2+2*x+8,[-2 9]); hold on
plot(E.roots,zeros(3,1),'o'); yline(0); xlabel('x'); ylabel('Cubic')
nexttile; fplot(@(x) x.^2-2*x-3,[-2 4]); yline(0); xlabel('x'); ylabel('Quadratic')
nexttile; fplot(@(x) x.^4-29*x.^2-132,[-6 6]); hold on
plot(E.Z(2,:),[0 0],'o'); yline(0); xlabel('x'); ylabel('Quartic')
nexttile; fplot(@(x) 5-2*x-exp(-x/4),[-16 4]); hold on
plot(E.Z(3,:),[0 0],'o'); yline(0); xlabel('x'); ylabel('Exponential equation')
figure('Name','Search and local minima')
tiledlayout(2,2)
nexttile; [X,Y] = meshgrid(-5:.025:5);
Z = X.^2+Y.^2+20*(sin(pi*X).^2+sin(pi*Y).^2);
contour(X,Y,Z,18); hold on
for j = 1:4
    plot(G.traces(:,1,j),G.traces(:,2,j),'k.-')
end
xlabel('x1'); ylabel('x2')
nexttile; semilogy(squeeze(median(G.records,2)))
legend('Annealing','Genetic'); xlabel('Calls'); ylabel('Median record')
nexttile; plot(H.grid,H.profile); hold on
plot(H.local(:,4),H.local(:,5),'o'); xlabel('Frequency (Hz)'); ylabel('Profile')
nexttile; plot(H.t,H.y,'.'); hold on
p = H.ref; z = 2*pi*p(3)*H.t;
plot(H.t,p(1)*cos(z)+p(2)*sin(z))
xlabel('Time (s)'); ylabel('Signal')
drawnow
end

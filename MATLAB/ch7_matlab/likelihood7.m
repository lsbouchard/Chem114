% Three independent trials. Rows index p, columns count hits.
p = (0:600)'/600;
P = [(1-p).^3  3*p.*(1-p).^2  3*p.^2.*(1-p)  p.^3];
assert(max(abs(sum(P,2)-1)) < 1e-12)
L = P(:,3);                   % k = 2
[peak,j] = max(L);
R = L/peak;
prior = 2*(1-p);
w = L.*prior;
post = w/trapz(p,w);
disp([p(j) peak trapz(p,L) trapz(p,post)])
assert(abs(p(j)-2/3) < 1e-12)
assert(abs(trapz(p,L)-1/4) < 1e-6)
assert(max(abs(post-30*p.^2.*(1-p).^2)) < 1e-8)
figure('Color','w','Position',[50 60 1000 425]);
set(gcf,'DefaultAxesFontSize',10)
subplot(1,3,1)
bar(0:3,P(p==.5,:),'FaceColor',[0 .44 .46])
xlabel('Hits k'); ylabel('Probability')
title('(a) p = 1/2')
subplot(1,3,2)
plot(p,R,'Color',[.69 .25 .12],'LineWidth',2)
xlabel('Efficiency p'); ylabel('Relative likelihood')
title('(b) k = 2'); ylim([0 1.08])
subplot(1,3,3)
plot(p,post,'Color',[.40 .26 .57],'LineWidth',2)
xlabel('Efficiency p'); ylabel('Posterior density')
title('(c) Prior 2(1-p)')

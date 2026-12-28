% Run lab20 first. Parametric simulation at the nine-point fit.
rng(114,'twister')
M = 4000; Z = zeros(M,3); changes = zeros(M,1);
mu = b(1)*exp(-b(2)*t)+b(3);
for j = 1:M
    ys = mu+s*randn(size(t));
    [p,~,~,~,~,es] = rate20(t,ys,s);
    Z(j,:) = p';
    changes(j) = sum(es(1:end-1).*es(2:end)<0);
end
disp([mean(Z)' std(Z)' sqrt(diag(V))])
disp(corrcoef(Z))
disp([sum(changes==8) mean(changes==8)])
disp(sum(Z(:,2)==.1 | Z(:,2)==2))
figure
subplot(1,2,1); scatter(Z(:,2),Z(:,3),5,'filled')
xlabel('Rate (1/s)'); ylabel('Baseline (mV)')
subplot(1,2,2); histogram(changes,-.5:1:8.5)
xlabel('Residual sign changes'); ylabel('Traces')

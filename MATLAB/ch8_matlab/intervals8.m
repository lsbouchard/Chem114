% Chapter 8. Four intervals from five independent voltages (mV).
x = [4.8 5.0 5.2 5.1 4.9];
s = 0.20; n = numel(x); xb = mean(x); z = 1.96;
m0 = 5.20; d0 = 0.10;                 % prior mean and SD
v = 1/(1/d0^2 + n/s^2);
m = v*(m0/d0^2 + n*xb/s^2);
center = [xb; m; xb; m];
sd = [s/sqrt(n); sqrt(v); s*sqrt(1+1/n); sqrt(s^2+v)];
limits = [center-z*sd center+z*sd];
disp('Mean CI, mean CrI, prediction, posterior prediction (mV)')
disp(limits)
% Vary the prior without changing the measurements.
mu0 = [5.20 5.20 5.50]; d = [1.00 0.10 0.05];
V = 1./(1./d.^2+n/s^2);
M = V.*(mu0./d.^2+n*xb/s^2);
disp('Posterior mean and 95% limits, one prior per row')
disp([M' (M-z*sqrt(V))' (M+z*sqrt(V))'])
% Predicting a single reading with the mean CI is a deliberate error.
N = 1:400;
half = z*s./sqrt(N);
pred = z*s*sqrt(1+1./N);
wrong = erf(z./sqrt(2*(N+1)));
disp('Coverage of the mean CI for a new reading at n = 5')
disp(wrong(n))
figure('Color','w','Position',[80 100 1000 375])
subplot(1,2,1)
teal = [0 .44 .46]; purple = [.4 .26 .59]; red = [.70 .25 .1];
semilogx(N,half,'Color',teal,'LineWidth',2); hold on
semilogx(N,pred,'Color',purple,'LineWidth',2)
xlabel('Independent readings'); ylabel('95% half-width (mV)')
title('(a) Same data, different targets'); grid on
set(gca,'XLim',[1 400],'XTick',[1 5 25 100 400],'YLim',[0 .6])
text(18,.14,'Mean','Color',teal,'FontWeight','bold')
text(9,.48,'Next reading','Color',purple,'FontWeight','bold')
subplot(1,2,2)
semilogx(N,100*wrong,'Color',red,'LineWidth',2); hold on
semilogx(N,95+0*N,'Color',purple,'LineWidth',2)
xlabel('Independent readings'); ylabel('Coverage of next reading (%)')
title('(b) Which interval predicts?'); grid on
set(gca,'XLim',[1 400],'XTick',[1 5 25 100 400],'YLim',[0 100])
text(5,84,'Prediction interval','Color',purple,'FontWeight','bold')
text(1.6,23,'Mean CI','Color',red,'FontWeight','bold')
plot(5,100*wrong(5),'o','Color',red,'MarkerFaceColor',red)
text(7,60,sprintf('%.1f%%',100*wrong(5)),'Color',red)

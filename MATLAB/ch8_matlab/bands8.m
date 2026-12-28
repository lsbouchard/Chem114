% Fluorescence standards in micromolar and responses in mV.
x = [0 0 1 1 2 2 3 3]';
y = [.11 .09 1.12 1.08 2.08 2.12 3.05 3.09]';
n = numel(x); X = [ones(n,1) x]; b = X\y;
se = norm(y-X*b)/sqrt(n-2);
t = 2.446911851;                      % six residual df
c = (0:.01:3)'; fit = b(1)+b(2)*c;
h = 1/n+(c-mean(x)).^2/sum((x-mean(x)).^2);
hc = t*se*sqrt(h); hp = t*se*sqrt(1+h);
k = find(c==2);
disp('Fit, mean half-width, new-reading half-width (mV)')
disp([fit(k) hc(k) hp(k)])
% Pointwise intervals. Subtract the fit so both bands are visible.
figure('Color','w','Position',[80 100 1000 375])
subplot(1,2,1)
plot(c,fit,'-','Color',[.07 .19 .29],'LineWidth',1.6); hold on
plot(x,y,'ko','MarkerFaceColor',[0 .44 .46]);
plot(2,2.130,'kd','MarkerFaceColor',[1 .72 .18]);
xlim([-.1 3.1]); ylim([-.2 3.4])
xlabel('Concentration (micromolar)'); ylabel('Signal (mV)')
title('(a) Calibration'); grid on
subplot(1,2,2)
fill([c;flipud(c)],[hp;-flipud(hp)],[.88 .84 .96]); hold on
fill([c;flipud(c)],[hc;-flipud(hc)],[.49 .82 .77])
plot(c,0*c,'k-',x,y-X*b,'ko','MarkerFaceColor','w')
plot(2,2.130-fit(k),'kd','MarkerFaceColor',[1 .72 .18])
xlabel('Concentration (micromolar)'); ylabel('Signal minus fit (mV)')
title('(b) Pointwise 95% limits'); grid on
ylim([-.105 .105]); xlim([-.1 3.1])
text(1.06,.087,'One new vial','Color',[.4 .26 .59],'FontWeight','bold')
text(1.3,.011,'Mean','Color',[0 .32 .33],'FontWeight','bold')
text(.71,.041,'New vial +0.042','Color',[.65 .22 .07])

function plots26(C,D,F)
figure('Name','Instrument checks')

subplot(2,2,1); semilogy(0:45,max(C.err,eps)); xlabel('Order'); ylabel('Matrix error')
subplot(2,2,2); plot(D.time,real(D.fid),'.',D.time,D.fit)
xlabel('Time (s)'); ylabel('FID')
subplot(2,2,3); plot(D.f,10*log10([D.P D.Pv]))
xlabel('Hz'); ylabel('PSD (dB re 1 V^2/Hz)')
subplot(2,2,4); w=max(F.R)/50; bin=min(50,1+floor(F.R/w));
bar(w*((1:50)-.5),accumarray(bin,1,[50 1])/(numel(F.R)*w),1); hold on
fplot(@(x) x.*exp(-x.^2/2),[0 5]); xlabel('Radius'); ylabel('Density')
figure('Name','Random walks')
plot(F.k,F.p,'o',F.k,F.ph,'.',F.k,F.q,'s',F.k,F.qh,'+')
xlim([-30 30]); xlabel('Position'); ylabel('Probability')
drawnow
end

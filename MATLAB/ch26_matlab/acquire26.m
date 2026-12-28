function D = acquire26(show)
% Time in s and voltage in mV. Run D = acquire26 for plots.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(125,'twister')
% @allan
fs=100; N=2^17; t=(0:N-1)'/fs;
x=2*randn(N,1)+cumsum(.02*randn(N,1));
m=2.^(0:11); av=zeros(size(m));
for j=1:numel(m)
    u=mean(reshape(x,m(j),[]),1);
    av(j)=mean(diff(u).^2)/2;
end
model=4./m+.02^2*(2*m.^2+1)./(6*m);
% @end
[~,k]=min(av); disp([m(k)/fs sqrt(av(k))])
assert(all(abs(av(1:6)./model(1:6)-1)<.15))
% @leak
n=(0:255)'; f=(0:128)'*fs/256;
y=cos(2*pi*12.66*n/fs);
w=[ones(256,1) .5-.5*cos(2*pi*n/256)];
z=fft(y.*w,4096); hz=(0:2048)'*fs/4096;
amp=abs(z(1:2049,:))./sum(w,1);
amp(2:end-1,:)=2*amp(2:end-1,:);
% @end
[~,peak]=max(amp); assert(all(abs(hz(peak)-12.66)<.04))
% Equivalent noise bandwidth of the unit-gain one-pole filter.
fc=4; a=exp(-2*pi*fc/fs);
white=randn(N,1); low=filter(1-a,[1 -a],white);
B=fs/2*(1-a)/(1+a);
assert(abs(var(low(201:end))-2*B/fs)<.006)
D=struct('t',t,'x',x,'tau',m/fs,'adev',sqrt(av),'model',sqrt(model),...
    'f',f,'hz',hz,'amp',amp,'bandwidth',B);
if show
    figure; subplot(2,1,1); loglog(m/fs,sqrt(av),'o',m/fs,sqrt(model))
    xlabel('Block time (s)'); ylabel('Allan deviation (mV)')
    subplot(2,1,2); plot(hz,20*log10(max(amp,1e-6)))
    axis([8 18 -85 2]); xlabel('Frequency (Hz)'); ylabel('Amplitude (dB)')
    legend('Rectangular','Hann')
end
end

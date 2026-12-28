function D = recover27(show)
% Optical modulation. Detector scale in mV. Times in s.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(126,'twister')
% @lock
fs=500; t=(0:999)'/fs; c=cos(2*pi*37*t); s=sin(2*pi*37*t);
X=[ones(size(t)) t sin(2*pi*60*t) cos(2*pi*60*t)];
h=c-X*(X\c); h=h/norm(h);
base=3+.8*t+2*sin(2*pi*60*t);
A=.12; sigma=1; y=base+A*c+sigma*randn(size(t));
estimate=h'*y/(h'*c); se=sigma/(h'*c);
uv=[X c s]\y;
% @end
onePhase=[X c]\y; assert(abs(onePhase(end)-estimate)<1e-10)
% @test
B=5000; score=zeros(B,2); cut=sqrt(2)*erfcinv(.02);
for j=1:100:B
    noise=sigma*randn(numel(t),100);
    q=h'*(base+noise)/sigma;
    score(j:j+99,:)=[q' q'+A/se];
end
rates=mean(score>cut,1);
predicted=.5*erfc(([cut cut-A/se])/sqrt(2));
disp([rates; predicted]); assert(max(abs(rates-predicted))<.035)
% @end
% @sg
j=(-4:4)'; V=[ones(9,1) j j.^2];
G=V\eye(9); smooth=G(1,:); deriv=fs*G(2,:);
assert(norm(G*V-eye(3))<1e-12)
p=exp(-.5*((-40:40)'/2).^2);
sg=conv(p,flipud(smooth'),'same');
box=conv(p,ones(9,1)/9,'same');
% @end
% @inv
n=128; u=(0:n-1)'; a=min(u,n-u);
kernel=exp(-a.^2/18); kernel=kernel/sum(kernel);
truth=exp(-.5*((u-55)/2).^2)+.65*exp(-.5*((u-64)/2).^2);
H=fft(kernel); obs=real(ifft(H.*fft(truth)))+.012*randn(n,1);
lambda=[1e-7 .003 .2]; Y=fft(obs);
rec=real(ifft(conj(H).*Y./(abs(H).^2+lambda)));
% @end
err=sqrt(mean((rec-truth).^2)); disp([estimate se;sg(41) box(41)])
assert(err(2)<err(1) && sg(41)>box(41))
D=struct('t',t,'y',y,'score',score,'cut',cut,'rates',rates,'theory',predicted,...
 'se',se,'est',estimate,'amp',hypot(uv(5),uv(6)),'pulse',[p sg box],...
 'obs',obs,'truth',truth,'rec',rec,'err',err,'deriv',deriv);
if show
    figure; subplot(2,1,1); plot(t,y); xlabel('Time (s)'); ylabel('mV')
    subplot(2,1,2); plot(u,[obs truth rec(:,2)])
    xlabel('Channel'); ylabel('Absorbance'); legend('Observed','Truth','Recovered')
end
end

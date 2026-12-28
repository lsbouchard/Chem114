function D=kinetics31(show)
% Exact event paths, endpoint law and a diffusion observation model.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(130,'twister')
% @events
time=0:.02:5; N=[10 100 10000]; paths=zeros(numel(time),3);
for k=1:3
    n=N(k); t=0; i=1;
    while i<=numel(time)
        rate=[.8*n .2*(N(k)-n)]; total=sum(rate);
        next=t-log(rand)/total;
        while i<=numel(time) && time(i)<next
            paths(i,k)=n/N(k); i=i+1;
        end
        n=n+1-2*(rand*total<rate(1)); t=next;
    end
end
% @end
assert(all(paths(:)>=0 & paths(:)<=1))
% Independent endpoint simulation of the first 10 molecules at 1 s.
B=5000; count=zeros(B,1);
for k=1:B
    t=0; n=10;
    while true
        total=.8*n+.2*(10-n); t=t-log(rand)/total;
        if t>1, break; end
        n=n+1-2*(rand*total<.8*n);
    end
    count(k)=n;
end
p=.2+.8*exp(-1); disp([mean(count) var(count);10*p 10*p*(1-p)])
assert(abs(mean(count)-10*p)<.12 && abs(var(count)-10*p*(1-p))<.25)
% @brown
dt=.02; diffu=.20; s=.06; steps=100;
X=[zeros(1,2000);cumsum(sqrt(2*diffu*dt)*randn(steps,2000))];
Y=X+s*randn(size(X)); v=diff(Y);
ms=mean(v(:).^2); lag=mean(mean(v(1:end-1,:).*v(2:end,:)));
est=[ms/(2*dt) (ms+2*lag)/(2*dt)]; disp(est)
% @end
assert(abs(est(2)-diffu)<.015)
% @filter
obs=Y(:,1); m=0; P=0; truth=zeros(steps,1);
np=3000; part=zeros(np,1); filtered=zeros(steps,1); neff=filtered;
for k=1:steps
    part=part+sqrt(2*diffu*dt)*randn(np,1);
    ell=-.5*((part-obs(k+1))/s).^2;
    w=exp(ell-max(ell)); w=w/sum(w);
    filtered(k)=sum(w.*part); neff(k)=1/sum(w.^2);
    % Systematic resampling after recording the weighted estimate.
    c=cumsum(w); c(end)=1; u=((0:np-1)'+rand)/np;
    [~,order]=sort([c;u]); r=cumsum(order<=np);
    part=part(min(np,1+r(order>np)));
    P=P+2*diffu*dt; gain=P/(P+s^2);
    m=m+gain*(obs(k+1)-m); P=(1-gain)*P; truth(k)=m;
end
% @end
assert(sqrt(mean((filtered-truth).^2))<.012)
D=struct('time',time,'paths',paths,'count',count,'est',est,...
 'X',X(:,1),'obs',obs,'filter',filtered,'reference',truth,'neff',neff);
if show
    figure; subplot(2,1,1); stairs(time,paths); hold on
    plot(time,.2+.8*exp(-time),'k'); xlabel('Time (s)'); ylabel('A fraction')
    subplot(2,1,2); plot(dt*(1:steps),[obs(2:end) filtered truth])
    xlabel('Time (s)'); ylabel('Position (micrometers)')
end
end

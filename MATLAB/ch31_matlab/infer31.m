function D=infer31(show)
% Calibrated initial amplitudes 0.65 and 0.35, zero blank, known noise.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(230,'twister')
t=linspace(0,6,31)'; sigma=.018;
model=@(q) .65*exp(-t*exp(q(1)))+.35*exp(-t*exp(q(2)));
y=model(log([.3;1.6]))+sigma*randn(size(t));
% @fit
loss=@(q) sum(((model(q)-y)/sigma).^2);
opt=optimset('Display','off','TolX',1e-9);
q=fminsearch(loss,log([.25;2]),opt); k=exp(q);
J=-t.*exp(-t*k').*(k'.*[.65 .35])/sigma;
C=(J'*J)\eye(2); L=chol(C,'lower');
local=k.*sqrt(diag(C));
% @end
% @boot
boot=zeros(300,2); mu=model(q);
for j=1:300
    z=mu+sigma*randn(size(t));
    [b,~,flag]=fminsearch(@(a) sum((model(a)-z).^2),q,opt);
    assert(flag>0 && b(1)<b(2),'Inspect failed or reversed fit')
    boot(j,:)=exp(b)';
end
% @end
% @posterior
q0=log([.3;1.5]); logp=@(a) -.5*loss(a)-.5*sum(((a-q0)/.8).^2);
draw=zeros(10000,2,4); accept=zeros(1,4);
for r=1:4
    a=q+L*[(-1)^r;2*(r>2)-1]*2;
    assert(a(1)<a(2))
    for j=1:10000
        b=a+1.6*L*randn(2,1);
        if b(1)<b(2) && log(rand)<logp(b)-logp(a)
            a=b; accept(r)=accept(r)+1;
        end
        draw(j,:,r)=exp(a)';
    end
end
% @end
d=draw(2001:end,:,:); post=reshape(permute(d,[1 3 2]),[],2);
batch=reshape(mean(reshape(post,200,[],2),1),[],2);
se=std(batch)/sqrt(size(batch,1));
means=squeeze(mean(d,1))';
tab=[k local std(boot)' mean(post)' std(post)' se'];
disp('Fit, local SE, bootstrap SD, posterior mean, SD, MCSE');disp(tab)
assert(all(accept>500 & accept<8500) && all(std(means)<.18*std(post)))
% Independent grid integration in log-rate coordinates.
ax=linspace(-3,2,301); [a,b]=ndgrid(ax,ax); logw=-inf(size(a));
for j=find(a<b)'
    logw(j)=logp([a(j);b(j)]);
end
w=exp(logw-max(logw(:))); w=w/sum(w(:));
check=w(:)'*exp([a(:) b(:)]);
assert(all(abs(mean(post)-check)<7*se+.001))
D=struct('t',t,'y',y,'mu',mu,'k',k,'C',C,'post',post,'boot',boot,...
 'tab',tab,'means',means,'check',check,'accept',accept/10000);
if show
    figure; subplot(1,2,1); plot(t,y,'o',t,mu); xlabel('Time (s)'); ylabel('Signal')
    subplot(1,2,2); plot(post(1:10:end,1),post(1:10:end,2),'.')
    xlabel('Slow rate (1/s)'); ylabel('Fast rate (1/s)')
end
end

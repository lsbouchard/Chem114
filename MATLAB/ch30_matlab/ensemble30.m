function D=ensemble30(show)
% Free energies in units of kBT. All coordinates dimensionless.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(129,'twister')
% @chain
U=@(x) 12*(x.^2-1).^2;
M=24000; x=zeros(M,4); x(1,:)=[-1 1 -1 1];
for j=2:M
    r=x(j-1,:); z=r+.13*randn(1,4);
    if rand<.1, z(3:4)=-r(3:4); end
    take=log(rand(1,4))<U(r)-U(z);
    r(take)=z(take); x(j,:)=r;
end
% @end
% Score each well indicator separately. Independent local innovations.
I=double(x(4001:end,:)>0); occ=mean(I);
batch=reshape(I,500,40,4);
se=std(reshape(mean(batch,1),40,4))/sqrt(40);
ess=var(I)./se.^2; ess(se==0)=NaN;
disp([occ;se;ess]); assert(all(abs(occ(3:4)-.5)<.10))
% @bias
V=@(x) 2*(x.^2-1).^2;
a=zeros(M,1); a(1)=-1;
for j=2:M
    r=a(j-1); z=r+.55*randn;
    if log(rand)<V(r)-V(z), r=z; end
    a(j)=r;
end
a=a(4001:end); logw=V(a)-U(a); w=exp(logw-max(logw));
w=w/sum(w); right=sum(w.*(a>0));
% @end
assert(abs(right-.5)<.12)
% @free
s=randn(20000,1); d=[.5 2 4];
du=.5*(s-d).^2+.7-.5*s.^2;
h=-du; top=max(h); weights=exp(h-top);
df=-top-log(mean(weights));
nw=sum(weights).^2./sum(weights.^2);
% @end
disp([df;nw]); assert(abs(df(1)-.7)<.04)
% @gibbs
rho=.90; g=zeros(10000,2); sd=sqrt(1-rho^2);
for j=2:size(g,1)
    g(j,1)=rho*g(j-1,2)+sd*randn;
    g(j,2)=rho*g(j,1)+sd*randn;
end
% @end
assert(abs(mean(g(:,1).*g(:,2))-rho)<.2)
% @hmc
q=0; step=.18; trace=zeros(6000,1);
for j=1:numel(trace)
    z=q; p=randn; E=(z^2+p^2)/2;
    for k=1:8
        p=p-step*z/2; z=z+step*p; p=p-step*z/2;
    end
    if log(rand)<E-(z^2+p^2)/2, q=z; end
    trace(j)=q;
end
% @end
assert(abs(std(trace)-1)<.05)
D=struct('chain',x,'occ',occ,'se',se,'ess',ess,'a',a,'w',w,...
    'right',right,'df',df,'nw',nw,'g',g,'hmc',trace);
if show
    figure; subplot(2,1,1); plot(x(:,1:2)); ylabel('Local x')
    subplot(2,1,2); plot(x(1:1000,3)); xlabel('Step'); ylabel('With flips')
end
end

function D=sample29(show)
% Illustrative independent and randomized-net estimates.
if nargin<1, show=true; end
old=rng; undo=onCleanup(@()rng(old)); rng(128,'twister')
% @generate
n=20000; u=rand(n,1); wait=-log1p(-u)/.25;
x=rand(n,1); keep=rand(n,1)<4*x.*(1-x);
accepted=x(keep);
C=[4 1.2;1.2 1]; L=chol(C,'lower');
pair=[20 5]+randn(n,2)*L';
% @end
assert(abs(mean(accepted)-.5)<.015 && abs(mean(keep)-2/3)<.02)
assert(norm(cov(pair)-C,'fro')<.25)
% @rare
plain=double(-log(rand(n,1))>8);
weighted=4*exp(-.75*wait).*(wait>8);
a=[plain weighted]; report=[mean(a);std(a)/sqrt(n)];
disp(report)
% @end
assert(abs(mean(weighted)-exp(-8))<6*std(weighted)/sqrt(n))
% @var
B=256; m=256; U=rand(m,B); g=@(x) exp(-2*x);
v=U(1:m/2,:); strata=((0:m-1)'+U)/m;
runs=[mean(g(U));mean((g(v)+g(1-v))/2);...
      mean(g(U)+.8*(U-.5));mean(g(strata))]';
exact=(1-exp(-2))/2; err=sqrt(mean((runs-exact).^2));
% @end
disp(err); assert(all(err(2:4)<err(1)))
% @net
net=sobolPair(m); val=zeros(B,2);
for j=1:B
    shift=uint32(floor(rand(1,2)*2^24));
    z=double(bitxor(net,repmat(shift,m,1)))/2^24;
    val(j,:)=[mean(exp(-sum(rand(m,2),2))) mean(exp(-sum(z,2)))];
end
% @end
target=(1-exp(-1))^2;
assert(all(abs(mean(val)-target)<6*std(val)/sqrt(B)))
D=struct('a',a,'runs',runs,'err',err,'exact',exact,'net',double(net)/2^24,...
 'val',val,'pair',pair,'accepted',accepted,'report',report);
if show
    figure; subplot(1,2,1); plot(D.net(:,1),D.net(:,2),'.'); axis square
    xlabel('u'); ylabel('v')
    subplot(1,2,2); semilogy(1:4,err,'o'); xlim([.5 4.5]); ylabel('RMSE')
    set(gca,'XTick',1:4,'XTickLabel',{'Plain','Pairs','Control','Strata'})
end
end

function q=sobolPair(n)
% Two-dimensional Sobol points as fixed-point integers.
v=zeros(24,2,'uint32'); v(:,1)=uint32(2.^(23:-1:0)');
v(1,2)=v(1,1);
for k=2:24
    v(k,2)=bitxor(v(k-1,2),bitshift(v(k-1,2),-1));
end
q=zeros(n,2,'uint32');
for j=1:n-1
    k=1; h=j;
    while mod(h,2)==0, k=k+1; h=h/2; end
    q(j+1,:)=bitxor(q(j,:),v(k,:));
end
assert(numel(unique(q(:,1)))==n && numel(unique(q(:,2)))==n)
end

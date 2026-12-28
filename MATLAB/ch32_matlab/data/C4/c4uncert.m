function out=c4uncert(P,fits,cal,stocks,Ka,Kd,sd,N)
% Propagate paired (plateau,tau) errors and common quantities.
% sd = [u(E4),u(E7),rel. B stock,rel. A dilution,extra rel. tau repeat].
% This small illustrative budget excludes individual transfer errors and lag.
assert(numel(sd)==5 && all(isfinite(sd)) && all(sd>=0) && ...
    isscalar(N) && N==floor(N) && N>=100,'Check uncertainty inputs.');
n=size(P,1); e=zeros(n,N); t=e;
for i=1:n
    z=fits{i}; assert(z.ok,'Failed run in propagation.');
    A=z.cov([1 3],[1 3]); [Q,W]=eig((A+A')/2);
    err=Q*diag(sqrt(max(0,diag(W))))*randn(2,N);
    e(i,:)=z.Einf+err(1,:);
    t(i,:)=(z.tau+err(2,:)).*(1+sd(5)*randn(1,N));
end
bd=cal+randn(N,2).*sd(1:2);
b=1+sd(3)*randn(N,1); a=1+sd(4)*randn(N,1);
st=stocks.*[a.*b b];
assert(all(t(:)>0) && all(st(:)>0) && all(a>0),'Nonphysical draws. Revisit the assumed errors.');
r=c4series(P,e,t,bd,st,Ka,Kd);
out.invalid=mean(~r.valid);
out.draws=[r.kf' r.kb' r.Kd'];
v=sort(out.draws(r.valid,:),1); m=size(v,1); out.pct=nan(3,3);
if m>=2
    out.pct=interp1((1:m)',v,1+(m-1)*[.025;.5;.975]);
end
end

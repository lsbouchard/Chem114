function r=s3solve(D,I,s,L)
% Internal vectorized solver. Each column represents one entire series.
% BH and Scott use donor excess. Direct fit uses both exact balances.
ok=all(s>0,1);
ss=s; ss(:,~ok)=1; h=I.*L./ss;
[mb,bb]=linefit(1./D,h); [ms,bs]=linefit(D,D.*h);
r.coef=[mb;bb;ms;bs]'; r.coef(~ok,:)=NaN;
kb=bb./mb; eb=1./bb; ks=ms./bs; es=1./ms;
bad=~ok | mb<=0 | bb<=0; kb(bad)=NaN; eb(bad)=NaN;
bad=~ok | ms<=0 | bs<=0; ks(bad)=NaN; es(bad)=NaN;
% Profile out the positive amplitude, then search in log K on a broad
% numerical interval. Boundary estimates cannot resolve both parameters.
lo=-4*ones(1,size(s,2)); hi=-lo; t=(sqrt(5)-1)/2;
for j=1:60
    a=hi-t*(hi-lo); b=lo+t*(hi-lo);
    left=loss(a)<=loss(b);
    hi(left)=b(left); lo(~left)=a(~left);
end
lk=(lo+hi)/2;
[~,r.x,e,r.pred]=loss(lk);
r.boundary=abs(lk)>3.999 | e<=0;
r.values=[kb;ks;10.^lk;eb;es;e]';
    function [err,x,amp,pred]=loss(logK)
        B=D+I+10.^(-logK);
        x=2*I.*D./(B+sqrt(B.^2-4*D.*I));
        F=x.*L;
        amp=max(0,sum(F.*s,1)./sum(F.^2,1));
        pred=F.*amp;
        err=sum((s-pred).^2,1);
    end
end
function [m,b]=linefit(x,y)
xc=x-mean(x,1); m=sum(xc.*(y-mean(y,1)),1)./sum(xc.^2,1);
b=mean(y,1)-m.*mean(x,1);
end

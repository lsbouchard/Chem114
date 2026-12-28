d=station114('S2'); h=d.h; u=h([1774 1783],1);
x=mean(u)+[-.3;0;.3]; sigma=.20;
logOdds=(u(2)-u(1))*(x-mean(u))/sigma^2;
p=1./(1+exp(-logOdds)); disp([x p abs(p-.5)<.45])

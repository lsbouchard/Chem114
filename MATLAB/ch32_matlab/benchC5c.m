d=station114('C5');
for h=[0 2], x=1000./(d.T+[h;0;0]);
p=polyfit(x,log(d.rate),1); disp(-8.314*p(1)); end

[x,y]=meshgrid(-12:12);
g=@(a,b) exp(-((x-a).^2+(y-b).^2)/6);
ref=g(0,0); frame=g(2,1)+1.12*g(-6,1);
score=conv2(frame,rot90(ref,2),'same');
[~,i]=max(score(:)); disp([x(i) y(i)])
score(x.^2+y.^2>16)=-Inf;
[~,i]=max(score(:)); disp([x(i) y(i)])

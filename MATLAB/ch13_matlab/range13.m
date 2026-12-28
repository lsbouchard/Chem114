rng(114,'twister')
B = 200000; g = 3; v = 6;
Z = randn(B,g);
scale = sqrt(sum(randn(B,v).^2,2)/v);
Q = (max(Z,[],2)-min(Z,[],2))./scale;
M = max(abs(Z(:,2:end)-Z(:,1)),[],2)./(sqrt(2)*scale);
x = sort(Q); y = sort(M);
k = ceil(0.95*B);
disp([x(k) y(k)])
disp([mean(Q>4.3392) mean(M>2.86275)])
disp([mean(Q>3*sqrt(3)) mean(M>4*sqrt(3/2))])

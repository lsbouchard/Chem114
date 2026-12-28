rng(114,'twister')
B = 50000; m = 20; m0 = 16;
Z = randn(m,B);
Z(m0+1:end,:) = Z(m0+1:end,:)+3.5;
P = erfc(abs(Z)/sqrt(2));
V = zeros(B,5); S = V;
for b = 1:B
    p = P(:,b);
    hit = [p adjust12(p)]<=0.05;
    V(b,:) = sum(hit(1:m0,:),1);
    S(b,:) = sum(hit(m0+1:end,:),1);
end
R = V+S;
fdp = V./max(R,1);
summary7 = [mean(V>0); mean(fdp); mean(S)/(m-m0)];
disp(summary7)
disp(std(fdp)/sqrt(B))

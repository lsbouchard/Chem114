function out = assay26
% Base MATLAB. Simulated log2 intensity changes after reference correction.
% Within each of eight donors the two sample labels were randomized.
D = [ 9 6  4  1 -2  2;  7 5  5  2  3  1;  6 8  6 -3 -1 -4; 10 7  3  4  2 -3;
      8 4  3  5  1  4;  5 5  4 -2 -4  3;  6 9 -1 -1  2 -2;  9 6  2  3 -2 -1];
n = size(D,1); m = size(D,2);
S = 2*(dec2bin(0:2^n-1,n)-'0')-1;
p = mean(abs(S*D)>=abs(sum(D,1)),1);
[ps,order] = sort(p);
adj = min(1,fliplr(cummin(fliplr(m*ps./(1:m)))));
bh = zeros(1,m); bh(order) = adj;
effect = mean(D/10,1);
disp('Mean log2 change, fold change, exact p and BH adjusted p')
disp([effect;2.^effect;p;bh])
% Spearman by midranks, permuting the paired second measurement only.
a = [1 2.5 2.5 4 5]'; b = [1 3 2 5 4]';
a = a-mean(a); b = b-mean(b);
rs = (a'*b)/(norm(a)*norm(b));
pr = mean(abs(perms(b)*a)>=abs(b'*a));
disp('Spearman statistic and exact two-sided p'); disp([rs pr])
assert(abs(pr-8/120)<1e-10 && all(diff(bh(order))>=0))
out = struct('delta',D/10,'effect',effect,'p',p,'bh',bh,'rs',rs,'pr',pr);
figure; 
subplot(1,2,1); plot(1:m,D'/10,'.'); hold on; plot(1:m,effect,'kd')
xlabel('Peptide'); ylabel('Paired log2 change')
subplot(1,2,2); plot(1:m,ps,'o',1:m,.05*(1:m)/m,'--')
xlabel('Rank'); ylabel('Probability'); legend('Ordered p','BH boundary')
end

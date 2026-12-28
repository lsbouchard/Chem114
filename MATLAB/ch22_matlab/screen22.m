% A tied score counts as half a win. Ties enter as blocks.
s = [.95 .85 .80 .80 .60 .55 .40 .35 .20 .10]';
y = [1 0 1 0 1 0 0 1 0 0]';
P = sum(y); N = numel(y)-P;
cut = unique(s,'sorted'); cut = flipud(cut);
M = s>=cut'; tp = (y'*M)'; fp = ((1-y)'*M)';
rec = tp/P; prec = tp./(tp+fp);
fpr = fp/N; f1 = 2*tp./(P+tp+fp);
auc = trapz([0;fpr],[0;rec]);
ap = sum(diff([0;rec]).*prec);
prTrap = trapz([0;rec],[1;prec]);
diffs = s(y==1)-s(y==0)';
assert(abs(auc-mean((diffs>0)+.5*(diffs==0),'all'))<1e-12)
pi0 = mean(y);
gain = @(x) (x-pi0)./((1-pi0)*x);
disp([cut tp fp rec prec f1 gain(rec) gain(prec)])
disp([auc ap prTrap mean((s-y).^2) -mean(y.*log(s)+(1-y).*log1p(-s))])
figure; subplot(1,2,1); plot([0;fpr],[0;rec],'o-')
xlabel('FPR'); ylabel('TPR')
subplot(1,2,2); stairs([0;rec],[prec;prec(end)])
xlabel('Recall'); ylabel('Precision')

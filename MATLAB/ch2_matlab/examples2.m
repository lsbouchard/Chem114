% Chapter 2. Compare strict and inclusive delivery limits.
v = [9.98 10.00 9.96 9.98 9.94 10.00 9.98 10.02 9.96];
disp([mean(v<9.98) mean(v<=9.98) mean(v==9.98)])
disp([mean(v) var(v,1) var(v) std(v)])
assert(sum(v<9.98)==3 && sum(v<=9.98)==6)
assert(abs(sum((v-mean(v)).^2)-.0048)<1e-12)

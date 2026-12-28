dye = ('A':'H')';
shift = [4.56;-7;2;5.40;4;-4.60;0.90;-3.30];
se = 2; a = 0.05; m = numel(shift);
p = erfc(abs(shift/se)/sqrt(2));
A = adjust12(p);
crit = sqrt(2)*erfcinv(a/m);
lo = shift-crit*se; hi = shift+crit*se;
disp(table(dye,shift,lo,hi,p,A))
disp(sum([p A]<=a,1))
disp(dye(A(:,3)<=a)')

d = [0; -1; 2; 2; 3; 4; 5; 6; 7]; % 0.1 cm^-1 per unit
x = d(d ~= 0);
n = numel(x);
a = abs(x);
r = 0.5 + sum(a > a',2) + 0.5*sum(a == a',2);
W = sum(r(x > 0));
mu = sum(r)/2;
V = sum(r.^2)/4;
bits = dec2bin(0:2^n-1,n) - '0';
W0 = bits*r;
p = mean(abs(W0-mu) >= abs(W-mu));
ps = mean(abs(sum(bits,2)-n/2) >= abs(sum(x>0)-n/2));
disp([W mu V p ps])
assert(abs(var(W0,1)-V) < 1e-12)

A = (d+d')/2;
shift = 0.1*median(A(triu(true(size(A)))));
z = (W-mu)/sqrt(V);
pn = erfc(abs(z)/sqrt(2));
disp([shift z pn])
if exist('signrank','file') && license('test','Statistics_Toolbox')
    [pe,~,st] = signrank(d,0,'method','exact');
    pa = signrank(d,0,'method','approximate');
    disp([st.signedrank pe pa])
    assert(abs(pe-p) < 1e-12 && abs(pa-pn) < 1e-10)
end

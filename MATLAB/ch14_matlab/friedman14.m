Y = [21 23 26; 37 36 41; 18 20 22; 30 30 34; 25 27 29];
[b,k] = size(Y); R = zeros(b,k);
for i = 1:b
    v = Y(i,:);
    R(i,:) = 1+sum(v'<v,1)+0.5*(sum(v'==v,1)-1);
end
D = sum(R,1)-b*(k+1)/2;
V = sum((R-(k+1)/2).^2,'all');
assert(V>0,'Every block is tied')
Q = (k-1)*sum(D.^2)/V;
W = Q/(b*(k-1));
pChi = gammainc(Q/2,(k-1)/2,'upper');
disp([sum(R,1) Q W pChi])
if exist('friedman','file') && license('test','Statistics_Toolbox')
    [pf,tbl] = friedman(Y,1,'off');
    assert(abs(tbl{2,5}-Q)<1e-10 && abs(pf-pChi)<1e-10)
end

P = perms(1:k); h = size(P,1);
idx = dec2base(0:h^b-1,h,b)-'0'+1;
T = zeros(h^b,k);
for i = 1:b
    row = R(i,:);
    T = T + row(P(idx(:,i),:));
end
U = sum((T-b*(k+1)/2).^2,2);
hits = nnz(U>=sum(D.^2));
pExact = hits/h^b;
disp([hits h^b pExact])

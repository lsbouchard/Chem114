Y = [21 23 26; 22 24 27; 23 25 28]; % one column per catalyst
y = Y(:);
R = 0.5 + sum(y > y',2) + 0.5*sum(y == y',2);
S = sum(reshape(R,3,3),1);
score = @(s) sum((s-15).^2)/(3*var(R));
H = score(S);
pChi = exp(-H/2);  % two degrees of freedom only
I = nchoosek(1:9,3);
H0 = zeros(1680,1);
q = 0;
for i = 1:size(I,1)
    J = nchoosek(setdiff(1:9,I(i,:)),3);
    s1 = sum(R(I(i,:)));
    for j = 1:size(J,1)
        s2 = sum(R(J(j,:)));
        q = q+1;
        H0(q) = score([s1 s2 45-s1-s2]);
    end
end
pExact = mean(H0 >= H-1e-12);
disp([S H pExact pChi])
assert(q == 1680 && abs(mean(H0)-2) < 1e-12)

pairs = [1 2; 1 3; 2 3];
P = zeros(3,1);
sets = nchoosek(1:6,3);
for j = 1:3
    v = reshape(Y(:,pairs(j,:)),[],1);
    r = 0.5 + sum(v > v',2) + 0.5*sum(v == v',2);
    P(j) = mean(abs(sum(r(sets),2)-10.5) >= ...
                abs(sum(r(1:3))-10.5));
end
[ps,ix] = sort(P);
adj = zeros(3,1);
adj(ix) = min(1,cummax([3;2;1].*ps));
disp([P adj])
if exist('kruskalwallis','file') && license('test','Statistics_Toolbox')
    [pk,tbl] = kruskalwallis(Y,[],'off');
    disp([tbl{2,5} pk])
    assert(abs(pk-pChi) < 1e-10 && abs(tbl{2,5}-H) < 1e-10)
end

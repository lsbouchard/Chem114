X = {[18 19 20 20 20 20 21 22], ...
     [21 22 22 23 24 24 25], [15 21 26 31 37]};
n = cellfun(@numel,X);
y = cellfun(@mean,X);
s2 = cellfun(@var,X);
[F,df,p] = welch13(n,y,s2);
disp([F df p])

G = games13(n,y,s2);
disp(G)
if exist('ttest2','file') && license('test','Statistics_Toolbox')
    [~,~,~,st] = ttest2(X{2},X{1},'Vartype','unequal');
    assert(abs(st.df-G(1,5))<1e-9)
    assert(abs(st.tstat-G(1,3)/G(1,4))<1e-9)
end

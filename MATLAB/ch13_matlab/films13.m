X = {[98 99 100 100 101 102 99 101], ...
     [95 99 101 103 105 109], [96 110 123 131], ...
     [98 99 101 103 104]};
n = cellfun(@numel,X);
y = cellfun(@mean,X);
s2 = cellfun(@var,X);
[F,df,p] = welch13(n,y,s2);
disp([F df p])
G = games13(n,y,s2);
disp(G)
figure
errorbar(G(:,3),1:6,G(:,7)-G(:,3),'horizontal','o')
yticks(1:6); yticklabels(compose('%d - %d',G(:,1:2)))
set(gca,'YDir','reverse'); ylim([0.5 6.5])
xline(0,'--'); xlabel('Lifetime difference (ps)')

X = [10 12 14 15;13 14 15 16;8 10 12 14;10 14 13 16];
Y = repmat([0 0 1 1],4,1);
flag = false(4); cut = zeros(4,1); area = cut;
win = @(u,v) mean((u>v')+0.5*(u==v'),'all');
for j = 1:4
    train = (1:4)'~=j;
    Z = X(train,:); L = Y(train,:);
    cut(j) = (mean(Z(L==0))+mean(Z(L==1)))/2;
    flag(j,:) = X(j,:)>=cut(j);
    area(j) = win(X(j,3:4)',X(j,1:2)');
end
disp([cut sum(flag~=Y,2) area])
disp([mean(flag==Y,'all') mean(area) win(X(Y==1),X(Y==0))])

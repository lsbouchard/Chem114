% A 4-by-4 Kohonen map of the 60 development spectra.
[X,y] = spectra23; X = X(1:60,:); y = y(1:60);
rng(114,'twister')
[i,j] = ndgrid(1:4,1:4); r = [i(:) j(:)];
W = X(randperm(60,16),:);
for epoch = 1:100
    f = (epoch-1)/99;
    eta = .3*(.03/.3)^f; width = 2*(.45/2)^f;
    for k = randperm(60)
        [~,b] = min(sum((W-X(k,:)).^2,2));
        h = exp(-sum((r-r(b,:)).^2,2)/(2*width^2));
        W = W+eta*h.*(X(k,:)-W);
    end
end
D = sum(X.^2,2)+sum(W.^2,2)'-2*X*W';
[loss,win] = min(D,[],2);
hits = accumarray(win,1,[16 1]);
level = accumarray(win,y,[16 1],@mean,NaN);
assert(sum(hits)==60)
disp([sum(hits==0) mean(sqrt(max(loss,0)))])
figure; imagesc(reshape(hits,4,4)); axis image; colorbar; title('Vials per node')

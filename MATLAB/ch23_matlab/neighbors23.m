% Compare three descriptions of the same development vials.
[X,y,wl] = spectra23;
X = X(1:60,:); y = y(1:60);
bands = {wl==466, wl==466 | wl==487, true(size(wl))};
gap = zeros(60,3);
for j = 1:3
    Z = X(:,bands{j});
    for i = 1:60
        d2 = sum((Z-Z(i,:)).^2,2);
        d2(i) = Inf;
        [~,k] = min(d2);
        gap(i,j) = abs(y(i)-y(k));
    end
end
disp(mean(gap))
disp(sum(gap(:,2) < gap(:,1)))

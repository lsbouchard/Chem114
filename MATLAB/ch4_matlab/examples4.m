% Two detector channels, four matched acquisitions.
x = [10;12;14;16];
y = [12;14;16;18];
Y = [y flipud(y)];
for j = 1:2
    d = Y(:,j)-x;
    C = cov(x,Y(:,j));
    v = C(1,1)+C(2,2)-2*C(1,2);
    disp([mean(d) std(d) C(1,2)])
    assert(abs(v-var(d)) < 1e-12)
end

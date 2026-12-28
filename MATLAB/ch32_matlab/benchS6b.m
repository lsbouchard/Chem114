d=station114('S6');
X=[ones(5,1) d.q(2:end)]; y=d.area.ratio;
disp(X\[y 1.02*y])

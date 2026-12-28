d=station114('T9');
x=[1 2 3 3 2 1]'-2; t=(1:6)'-3.5;
disp([x'*t x'*(t.^2) abs(diff(d.zero))])

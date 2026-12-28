d=station114('S2');
w=[0;1;.5;0]; C=d.cubic.C;
disp(sqrt(w'*C*w)/(2*d.cubic.B))

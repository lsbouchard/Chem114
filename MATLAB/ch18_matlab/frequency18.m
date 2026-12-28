function [tab,Q] = frequency18(t,y)
% Time in ms and voltage in mV. Column data, frequency in kHz.
t = t(:); y = y(:); s = .05;
X = @(v) [ones(size(t)) cos(2*pi*v*t) sin(2*pi*v*t)];
Q = @(v) norm((y-X(v)*(X(v)\y))/s)^2;
tab = [];
for left = [.05 .55]
    v = left+(0:400)*.001;
    q = arrayfun(Q,v);
    idx = find(q(2:end-1)<q(1:end-2) & q(2:end-1)<=q(3:end))+1;
    tab = [tab; v(1) q(1); v(end) q(end)];
    for j = idx(:)'
        [z,w] = fminbnd(Q,v(j-1),v(j+1),optimset('TolX',1e-11));
        tab(end+1,:) = [z w];
    end
end
tab = sortrows(tab,2);
end

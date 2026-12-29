d=station114('S7');
r=diff(d.y); q=r(2)/r(1);
tau=-d.h/log(q); B=(d.y(2)-q*d.y(1))/(1-q);
disp([tau B])

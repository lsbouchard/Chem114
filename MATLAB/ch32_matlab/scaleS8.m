d=station114('S8'); a=d.line;
beta=1000*a.slope; delta=2.571*1000*a.se;
disp([beta beta-delta beta+delta])
disp([d.pair(:) d.se(:)])
disp([d.B.center(:) d.B.width(:)])
assert(abs(beta+74.43)<.03)
assert(all(d.se>0) && ~d.flag)


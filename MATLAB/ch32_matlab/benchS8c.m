d=station114('S8');
c=sort(d.B.center(:)); disp((c(1:2)+c(4:-1:3))/2)
disp([1000*d.line.slope .10/d.line.slope])

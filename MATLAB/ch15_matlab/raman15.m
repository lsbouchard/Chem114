x = [-2 -1 -1 0 0 1 1 2  -2 -1 -1 0 0 1 9 10];
I = nchoosek(1:16,8);
C = {@mean,@median};
T = zeros(size(I,1),2);
for k = 1:size(I,1)
    a = false(1,16);
    a(I(k,:)) = true;
    for h = 1:2
        T(k,h) = spread15({x(a),x(~a)},C{h});
    end
end
obs = T(1,:);
hits = sum(T >= obs-1e-10,1);
pExact = hits/size(T,1);
disp([hits; pExact])

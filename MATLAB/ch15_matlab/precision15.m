heat = {[98 99 100 101 102], [98 100 102 104 106]};
rates = {[18 19 20 20 20 20 21 22], ...
         [21 22 22 23 24 24 25], [15 21 26 31 37]};
peaks = {[-2 -1 -1 0 0 1 1 2], [-2 -1 -1 0 0 1 9 10]};
samples = {heat,rates,peaks};
centers = {@mean,@median};
tests = {'LeveneAbsolute','BrownForsythe'};
check = exist('vartestn','file') && ...
        license('test','Statistics_Toolbox');
R = zeros(6,4);
for k = 1:3
    X = samples{k};
    y = [X{:}];
    id = repelem(1:numel(X),cellfun(@numel,X));
    for h = 1:2
        [F,df,p] = spread15(X,centers{h});
        R(2*k-2+h,:) = [F df p];
        if check
            [q,s] = vartestn(y(:),id(:),'Display','off',...
                    'TestType',tests{h});
            assert(abs(q-p)<1e-10 && abs(s.fstat-F)<1e-10)
            assert(isequal(s.df(:)',df))
        end
    end
end
disp(R)

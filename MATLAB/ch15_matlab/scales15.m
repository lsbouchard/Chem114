cells = {[-7 -5 -4 -2 -1 0 0 1 2 3 5 8], ...
         [-6 -4 -3 -1 1 2 2 4 5 6 8 10], ...
         [-22 -15 -11 -8 -4 -1 2 6 9 14 19 23]};
heat = {[98 99 100 101 102], [98 100 102 104 106]};
rates = {[18 19 20 20 20 20 21 22], ...
         [21 22 22 23 24 24 25], [15 21 26 31 37]};
peaks = {[-2 -1 -1 0 0 1 1 2], [-2 -1 -1 0 0 1 9 10]};
samples = {cells,heat,rates,peaks};
check = exist('vartestn','file') && ...
        license('test','Statistics_Toolbox');
R = zeros(4,4);
for j = 1:4
    X = samples{j};
    n = cellfun(@numel,X);
    [B,pB] = bartlett15(n,cellfun(@var,X));
    [K,pK] = fligner15(X);
    R(j,:) = [B pB K pK];
    if check
        id = repelem(1:numel(X),n); y = [X{:}];
        [p,s] = vartestn(y(:),id(:),'Display','off',...
                        'TestType','Bartlett');
        assert(abs(s.chisqstat-B)<1e-10 && abs(p-pB)<1e-10)
    end
end
format short g
disp(R)

last = 10:50;
T = zeros(numel(last),2);
for i = 1:numel(last)
    X = peaks;
    X{2}(end) = last(i);
    T(i,1) = bartlett15([8 8],cellfun(@var,X));
    T(i,2) = fligner15(X);
end
figure
plot(last,T,'LineWidth',1.5)
xlabel('Largest offset (0.1 cm^{-1})')
ylabel('Test statistic')
legend('Bartlett','Fligner-Killeen','Location','northwest')

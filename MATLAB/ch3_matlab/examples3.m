% Chem 114, Chapter 3. Run one section at a time or run this file.

%% Poisson probability and normal bin area
lambda = 10;
k = 0:26;
mass = exp(-lambda).*lambda.^k./factorial(k);
edges = -0.5:1:26.5;
approx = diff(0.5*erfc((lambda-edges)/sqrt(2*lambda)));
bar(k,mass); hold on
plot(k,approx,'o-'); hold off
xlabel('Count'); ylabel('Probability')
legend('Poisson','Normal bin area')
disp([mass(11) approx(11) sum(mass) sum(approx)])

%% Independent classes and the Welch interval
if ~isempty(which('ttest2'))
    [x,y,w] = welch3;
    [~,p,ci,s] = ttest2(x,y,'Vartype','unequal');
    disp([s.tstat s.df p ci(:)'])
    assert(max(abs([s.tstat-w.t s.df-w.df p-w.p ci(:)'-w.ci']))<1e-8);assert(abs(w.change-11.69292)<1e-10)
else
    welch3
end

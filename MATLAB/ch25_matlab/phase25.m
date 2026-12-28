function out = phase25(useToolbox)
% Two simultaneous channels in mV. Each pair of test signals comes
% from one specimen. Only the readout coordinates change.
if nargin==0, useToolbox = false; end
rng(114,'twister')
y = .2+1.8*rand(200,1); phi = .25*(2*rand(200,1)-1);
X = y.*[cos(phi) sin(phi)]+.03*randn(200,2);
A = X(1:120,:); b = y(1:120); T = X(121:end,:); t = y(121:end);
Z = [T; -T(:,2) T(:,1)]; target = [t;t];
f = @(M) hypot(M(:,1),M(:,2));
line = @(M) [ones(size(M,1),1) M];
P = line(Z)*(line(A)\b);
D = sum(Z.^2,2)+sum(A.^2,2)'-2*Z*A';
[~,idx] = sort(D,2); P(:,2) = mean(b(idx(:,1:5)),2);
P(:,3) = line(f(Z))*(line(f(A))\b);
names = {'Linear','5-NN','Magnitude'};
assert(max(abs(P(1:80,3)-P(81:end,3)))<1e-12)
if useToolbox
    assert(~isempty(which('fitrnet')) && ~isempty(which('fitrensemble')), ...
       'Install Statistics and Machine Learning Toolbox or run phase25 without arguments.')
    rng(114,'twister')
    trees = fitrensemble(A,b,'Method','Bag','NumLearningCycles',150);
    gp = fitrgp(A,b,'KernelFunction','squaredexponential');
    net = fitrnet(A,b,'LayerSizes',[12 6],'Standardize',true);
    P = [P predict(trees,Z) predict(gp,Z) predict(net,Z)];
    names = [names {'Bag','GP','Network'}];
    disp('Largest paired change: bag, GP, network (mM)')
    disp(max(abs(P(1:80,4:6)-P(81:end,4:6)),[],1))
    B = Z; g = zeros(size(Z,1),1);
    for j = 1:4
        g = g+predict(trees,B)/4;
        B = [-B(:,2) B(:,1)];
    end
    disp('Four-view trees: maximum paired change and RMSE (mM)')
    disp([max(abs(g(1:80)-g(81:end))) sqrt(mean((g-target).^2))])
    assert(max(abs(g(1:80)-g(81:end)))<1e-10)
    % Positive class is at or above 1.10 mM. Scores are margins.
    raw = fitcsvm(A,b>=1.10,'KernelFunction','gaussian','KernelScale',.30);
    mag = fitcsvm(f(A),b>=1.10,'KernelFunction','linear');
    for c = 1:2
        if c==1, model = raw; test = Z; else, model = mag; test = f(Z); end
        [call,score] = predict(model,test);
        pos = model.ClassNames==true;
        for j = 1:2
            v = (1:80)'+80*(j-1); truth = target(v)>=1.10;
            C = confusionmat(truth,call(v),'Order',[false true]);
            [~,~,~,auc] = perfcurve(truth,score(v,pos),true);
            fprintf('Model %d, view %d, AUC %.3f. Rows true 0/1, columns called 0/1\n',c,j,auc)
            disp(C)
        end
    end
end
err = target-P;
rmse = sqrt([mean(err(1:80,:).^2); mean(err(81:end,:).^2)]);
disp('Matched and rotated RMSE (mM)'); disp(names); disp(rmse)
out = struct('train',A,'response',b,'test',Z,'target',target,'pred',P,'rmse',rmse);
figure; tiledlayout(1,2)
nexttile; plot(Z(1:80,1),Z(1:80,2),'o',Z(81:end,1),Z(81:end,2),'.')
axis equal; xlabel('I (mV)'); ylabel('Q (mV)'); legend('Original','Rotated')
nexttile; bar(rmse'); set(gca,'XTickLabel',names); ylabel('RMSE (mM)')
legend('Original','Rotated')
end

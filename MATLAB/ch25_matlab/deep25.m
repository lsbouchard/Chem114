function out = deep25
% Deep Learning Toolbox, CPU. Both views of each test vial stay paired.
p = phase25;
A = p.train; b = p.response; Z = p.test; y = p.target;
R = @(X) hypot(X(:,1),X(:,2));
U = {A,R(A)}; V = {Z,R(Z)};
P = zeros(160,2);
for j = 1:2
    rng(114,'twister')
    X = U{j}; T = V{j};
    layers = [featureInputLayer(size(X,2),Normalization="zscore")
              fullyConnectedLayer(12)
              tanhLayer
              fullyConnectedLayer(1)];
    opt = trainingOptions("adam",MaxEpochs=160,MiniBatchSize=24, ...
        InitialLearnRate=.01,Shuffle="every-epoch", ...
        ExecutionEnvironment="cpu",Verbose=false);
    net = trainnet(X,b,layers,"mse",opt);
    P(:,j) = minibatchpredict(net,T,ExecutionEnvironment="cpu");
end
d = y-P;
rmse = sqrt([mean(d(1:80,:).^2);mean(d(81:end,:).^2)]);
disp('Columns: voltage pair, magnitude. Rows: original, rotated (mM)')
disp(rmse)
gap = max(abs(P(1:80,:)-P(81:end,:)),[],1);
assert(all(isfinite(P(:))) && gap(2)<1e-5)
disp('Largest absolute change on rotation (mM)'); disp(gap)
out = struct('pred',P,'rmse',rmse,'change',gap,'target',y);
figure; tiledlayout(1,2)
for j = 1:2
    nexttile; plot(y(1:80),P(1:80,j),'o',y(81:end),P(81:end,j),'.',[0 2],[0 2],'k--')
    xlabel('Reference (mM)'); ylabel('Network (mM)'); legend('Original','Rotated')
    if j==1, title('Two channels'); else, title('Magnitude'); end
end
end

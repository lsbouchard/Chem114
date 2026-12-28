function out = controls21
% Base MATLAB. Negative control and sample-size curve, development vials only.
[X,y,wl,S,g] = spectra21;
X = X(1:60,:); y = y(1:60);
S = S(g<=60,:); g = g(g<=60);
d = sum(S.^2,2)+sum(S.^2,2)'-2*(S*S');
F = [mod((0:179)',3) mod(g-1,3)];
near = zeros(180,2);
for k = 1:2
    D = d; D(F(:,k)==F(:,k)') = Inf;
    [~,j] = min(D,[],2); near(:,k) = g(j);
end
assert(all(near(:,1)==g) && all(near(:,2)~=g))
rng(114,'twister')
errors = zeros(501,2);
for b = 1:501
    if b==1, z = y; else, z = y(randperm(60)); end
    errors(b,:) = sqrt(mean((z(near)-z(g)).^2,1));
end
disp('RMSE (mM), scan and vial splits: labels, then shuffled RMS')
disp([errors(1,:); sqrt(mean(errors(2:end,:).^2,1))])
disp('Exact shuffled RMS for vial split'); disp(sqrt(2)*std(y))
% Learning curves. One prespecified algorithm per column.
n = (8:8:48)'; loss = zeros(numel(n),3);
one = [ones(60,1) X(:,wl==466)];
rng(115,'twister')
for b = 1:20
    perm = randperm(60);
    for k = 1:5
        v = perm((k-1)*12+(1:12));
        pool = perm(~ismember(perm,v));
        for h = 1:numel(n)
            u = pool(1:n(h));
            p = ridge21(X(u,:),y(u),X,1e-4);
            a = one(u,:)\y(u);
            loss(h,:) = loss(h,:)+[mean((p(u)-y(u)).^2) ...
                mean((p(v)-y(v)).^2) mean((one(v,:)*a-y(v)).^2)];
        end
    end
end
curve = sqrt(loss/100);
disp('n, ridge train, ridge validation, 466 nm validation (mM)')
disp([n curve])
out = struct('errors',errors,'sizes',n,'curve',curve, ...
             'labels',y,'near',near,'group',g);
figure; tiledlayout(1,2)
nexttile; histogram(errors(2:end,2),18)
xline(errors(1,2)); xlabel('Vial-split RMSE (mM)'); ylabel('Shuffles')
nexttile; plot(n,curve,'o-'); xlabel('Training vials'); ylabel('RMSE (mM)')
legend('Ridge train','Ridge validation','466 nm validation')
end

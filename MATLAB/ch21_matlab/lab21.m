% Run from ch21_matlab. Base MATLAB. Synthetic measurements.
[X,y,wl,S,group,a] = spectra21;
tr = (1:60)'; ca = (61:90)'; te = (91:120)';
fold = mod(tr-1,5)+1;
lam = 10.^(-6:1:2);
cv = zeros(60,numel(lam)); pc = zeros(60,12);
for j = 1:5
    u = tr(fold~=j); v = tr(fold==j);
    for h = 1:numel(lam)
        cv(v,h) = ridge21(X(u,:),y(u),X(v,:),lam(h));
    end
    mx = mean(X(u,:)); my = mean(y(u));
    [~,~,W] = svd(X(u,:)-mx,'econ');
    for h = 1:12
        L = W(:,1:h);
        coef = ((X(u,:)-mx)*L)\(y(u)-my);
        pc(v,h) = my+(X(v,:)-mx)*L*coef;
    end
end
R = sqrt(mean((cv-y(tr)).^2,1));
Rp = sqrt(mean((pc-y(tr)).^2,1));
[~,i] = min(R); [~,h] = min(Rp);
[pred,b,b0] = ridge21(X(tr,:),y(tr),X,lam(i));
mx = mean(X(tr,:)); my = mean(y(tr));
[U,T,W] = svd(X(tr,:)-mx,'econ');
score = (X-mx)*W;
pcr = my+score(:,1:h)*(score(tr,1:h)\(y(tr)-my));
singleBand = [ones(120,1) X(:,wl==466)];
singlePred = singleBand*(singleBand(tr,:)\y(tr));
% Split conformal interval. Freeze model before using calibration labels.
alpha = .1;
sc = sort(abs(y(ca)-pred(ca)));
rankQ = ceil((numel(sc)+1)*(1-alpha));
sc = [sc;Inf]; q = sc(rankQ);
shift = b0+(X(te,:)+.35*a)*b;
% Only now examine the reserved test labels.
Y = y(te);
err = Y-[my*ones(size(Y)) singlePred(te) pcr(te) pred(te) shift];
rmse = sqrt(mean(err.^2)); mae = mean(abs(err));
r2 = 1-sum(err.^2)/sum((Y-mean(Y)).^2);
coverage = sum(abs(err(:,4:5))<=q);
format long g
disp('Lambda and CV RMSE'); disp([lam' R'])
disp('PC count and CV RMSE'); disp([(1:12)' Rp'])
disp('Test rows: mean, 466 nm, PCR, ridge, shifted ridge')
disp([rmse' mae' r2'])
disp('Rank, half-width, original and shifted counts'); disp([rankQ q coverage])
disp('First PC fractions, test prediction and shift')
frac = diag(T).^2/sum(diag(T).^2); disp(frac(1:5)')
disp([Y(1) pred(61) pred(91) shift(1)-pred(91)])
assert(all(abs(pred-(X*b+b0))<1e-10))
% Compare two scan partitions on development data only, 1-NN.
idx = find(group<=60); gs = group(idx); ss = S(idx,:);
F = [mod(idx-1,3)+1 mod(gs-1,3)+1];
near = zeros(numel(idx),2);
for c = 1:2
    for j = 1:3
        u = find(F(:,c)~=j); v = find(F(:,c)==j);
        D = sum(ss(v,:).^2,2)+sum(ss(u,:).^2,2)'-2*ss(v,:)*ss(u,:)';
        [~,nn] = min(D,[],2);
        near(v,c) = gs(u(nn));
    end
end
disp('Same-vial counts and scan RMSE')
disp(sum(near==gs,1)); disp(sqrt(mean((y(near)-y(gs)).^2,1)))
figure; tiledlayout(2,2)
nexttile; plot(wl,X(tr,:)'); xlabel('nm'); ylabel('Absorbance')
nexttile; semilogx(lam,R,'o-'); xlabel('Penalty'); ylabel('CV RMSE')
nexttile; plot(Y,pred(te),'o',[0 2],[0 2],'--')
xlabel('Reference (mM)'); ylabel('Ridge (mM)')
nexttile; plot(Y,err(:,4:5),'o'); yline(0)
xlabel('Reference (mM)'); ylabel('Reference minus prediction (mM)')
legend('Matched','Shifted')

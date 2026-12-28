function out = guard22
% Base MATLAB. One fixed spectral quality-control screen on three views.
[X,y,wl,~,~,a] = spectra22;
A = X(1:60,:); C = X(61:90,:); T = X(91:120,:);
mu = mean(A); [~,S,V] = svd(A-mu,'econ');
W = V(:,1:4); s = diag(S); scale = s(1:4)'/sqrt(59);
Q = @(Z) sum(((Z-mu)-((Z-mu)*W)*W').^2,2);
D2 = @(Z) sum((((Z-mu)*W)./scale).^2,2);
cut = max(Q(C));
spike = T; spike(:,wl==541) = spike(:,wl==541)+.25;
Z = [T; spike; T+.35*a];
q = reshape(Q(Z),30,3); d = reshape(D2(Z),30,3);
z = reshape(ridge22(A,y(1:60),Z,1e-4),30,3);
err = y(91:120)-z; accept = q<=cut;
count = sum(accept,1);
rmse = sqrt(sum(accept.*err.^2,1)./count); % NaN if no accepted vials
disp('Cutoff, number flagged, retained fraction and RMSE among retained')
disp(cut); disp([30-count;count/30;rmse])
out = struct('q',q,'d',d,'cut',cut,'err',err);
figure; tiledlayout(1,2)
nexttile; semilogy(d,q,'o'); yline(cut,'--')
xlabel('Squared score distance'); ylabel('Squared residual length')
legend('Original','Spike','Analyte-like')
nexttile; plot(1:30,err,'o'); yline(0)
xlabel('Test vial'); ylabel('Reference minus prediction (mM)')
end

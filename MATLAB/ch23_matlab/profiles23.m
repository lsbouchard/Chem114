function out = profiles23(maps)
% Synthetic nonnegative peptide signals. Rows are cells, not independent donors.
% profiles23(true) adds t-SNE and UMAP in Statistics and Machine Learning Toolbox.
if nargin==0, maps = false; end
rng(114,'twister')
donor = repelem((1:8)',30); n = length(donor);
batch = repmat([1;2],n/2,1);
t = rand(n,1);
H0 = [(1-t).^2 2*t.*(1-t) t.^2];
D0 = kron(eye(3),ones(12,1))+.08*rand(36,3);
offset = .09*randn(8,36);
X = (H0*D0'+.025).*exp(.13*randn(n,36)+offset(donor,:));
X(:,1:6) = X(:,1:6)+.32*(batch==2);
train = donor<=6;
Y = X(train,:); k = 3;
D = rand(36,k); D = D./vecnorm(D);
H = rand(size(Y,1),k);
lambda = .025;
% Proximal gradient for codes and projected gradient for atoms.
for j = 1:400
    H = max(0,H-((H*D'-Y)*D+lambda)/norm(D)^2);
    D = max(0,D-(D*H'-Y')*H/norm(H)^2);
    D = D./max(1,vecnorm(D));
end
% New donors: hold dictionary fixed.
Z = X(~train,:); B = zeros(size(Z,1),k);
for j = 1:150
    B = max(0,B-((B*D'-Z)*D+lambda)/norm(D)^2);
end
rel = norm(Z-B*D','fro')/norm(Z,'fro');
null = norm(Z-mean(Y),'fro')/norm(Z,'fro');
disp('Relative error on two new donors: fixed mean and dictionary')
disp([null rel])
assert(all(vecnorm(D)<=1+1e-10) && all(B(:)>=0))
figure; tiledlayout(1,2)
nexttile; plot(1:36,D); xlabel('Peptide index'); ylabel('Atom loading')
nexttile; plot(Z(1,:),'o'); hold on; plot(B(1,:)*D','-')
xlabel('Peptide index'); ylabel('Intensity'); legend('Held out','Reconstruction')
% Separate exploratory exercise using all cells. No labels enter the maps.
L = log1p(X); [U,S,~] = svd(L-mean(L),'econ'); PCs = U(:,1:10)*S(1:10,1:10);
views = {PCs(:,1:2)}; names = {'PCA'};
if maps
    assert(~isempty(which('umap')) && ~isempty(which('tsne')), ...
        'Use Statistics and Machine Learning Toolbox R2026a or later, or run profiles23.')
    rng(114,'twister')
    views{2} = tsne(PCs,Perplexity=20);
    rng(114,'twister')
    views{3} = umap(PCs,NumNeighbors=15,Reproducible=true);
    names = {'PCA','t-SNE','UMAP'};
end
original = neighbors(PCs); stats = zeros(numel(views),3);
figure; tiledlayout(2,numel(views))
for j = 1:numel(views)
    M = views{j}; J = neighbors(M);
    shared = zeros(n,1);
    for i = 1:n, shared(i) = numel(intersect(J(i,:),original(i,:))); end
    stats(j,:) = [mean(shared)/10 mean(batch(J)==batch,'all') mean(donor(J)==donor,'all')];
    nexttile(j); scatter(M(:,1),M(:,2),15,t,'filled'); title(names{j}); ylabel('Latent coordinate')
    nexttile(numel(views)+j); scatter(M(:,1),M(:,2),15,batch,'filled'); ylabel('Batch')
end
disp('Overlap, same batch, same donor'); disp(stats)
out = struct('X',X,'D',D,'test',Z,'codes',B,'t',t,'donor',donor,'batch',batch, ...
    'views',{views},'metrics',stats,'relative',[null rel],'PCs',PCs);
end

function J = neighbors(A)
d = sum(A.^2,2)+sum(A.^2,2)'-2*(A*A');
d(1:size(A,1)+1:end) = Inf;
[~,ord] = sort(d,2); J = ord(:,1:10);
end

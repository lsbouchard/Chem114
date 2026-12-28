function out=diamond114
% Synthetic doublets. Shifts in MHz from a nominal frequency.
% One hidden layer, random frozen weights, ridge output. No toolboxes.
state=rng; reset=onCleanup(@()rng(state)); rng(114,'twister')
f=-14:.5:14;
line=@(c,g) 1./(1+4*((f-c)./g).^2);
signal=@(s,g) line(s-4,g)+.9*line(s+4,g);
u=linspace(-2,2,501)'; X=signal(u,4)+.025*randn(numel(u),numel(f));
W=randn(numel(f),80)/3; bias=randn(1,80);
features=@(x) [ones(size(x,1),1),tanh(x*W+bias)];
H=features(X); w=(H'*H+.03*eye(size(H,2)))\(H'*u);
% Untouched spectra. Test interpolation, extrapolation and a width shift.
out=zeros(3,4); grid=(-6:.01:6)'; M=signal(grid,4);
for j=1:3
 truth=linspace(-1.95,1.95,151)';
 if j==2,truth=linspace(3,5,151)';end
 Z=signal(truth,4+2*(j==3))+.025*randn(numel(truth),numel(f));
 learned=features(Z)*w;
 [~,k]=min(sum(M.^2,2)-2*M*Z',[],1);
 physical=grid(k(:)); err=[learned physical]-truth;
 out(j,:)=[sqrt(mean(err.^2,1)),mean(err,1)];
end
disp('Rows: in range, shifted centers, wider dips. RMSE then bias, network then grid (MHz).')
disp(out)
assert(all(isfinite(out(:))) && out(1,2)<.1 && out(2,2)<.1);
end

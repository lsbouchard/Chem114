function z=s3fit(P,L)
% One donor, one wavelength. Columns of P are D0, I0 (both mol/L),
% mixture A, donor-only A, iodine-only A. All three solvent referenced.
% L is path in cm. Three simultaneous least squares comparisons.
assert(isnumeric(P) && isreal(P) && size(P,2)==5 && size(P,1)>=3 && ...
    all(isfinite(P(:))) && all(P(:,1)>0) && all(P(:,2)>0) && ...
    numel(unique(P(:,1)))>=3,'Use finite data and at least three positive donor levels.');
assert(isscalar(L) && isfinite(L) && L>0,'Path must be positive in cm.');
D=P(:,1); I=P(:,2); s=P(:,3)-P(:,4)-P(:,5);
assert(any(s>0),'No positive feature. Recheck wavelength, controls and signal.');
q=s3solve(D,I,s,L);
z.D=D; z.I=I; z.s=s; z.estimates=q.values; z.boundary=q.boundary;
z.K=q.values(1,3); z.delta=q.values(1,6);
z.x=q.x; z.fitted=q.pred; z.residual=s-q.pred;
z.controlEps=[P(:,4)./(L*D), P(:,5)./(L*I)];
z.epsComplex=z.delta+mean(sum(z.controlEps,2));
z.coefficients=q.coef;
z.fraction=z.x./I;
% Sum of squared residuals vs trial K, after optimizing contrast.
k=logspace(-4,4,321);
B=I+D+1./k;
X=2*I.*D./(B+sqrt(B.^2-4*I.*D)); F=L*X;
E=max(0,sum(F.*s,1)./sum(F.^2,1));
z.profile=[k' E' sum((s-F.*E).^2,1)'];
if any(~isfinite(z.estimates(1,[1 2])))
    warning('S3:linear','At least one reciprocal estimate is undefined or nonphysical. Inspect signals and coefficients.');
end
if z.boundary
    warning('S3:boundary','Fit at numerical boundary. No resolved interior solution. Inspect the profile.');
end
end

function out=s6reduce(S,P,window,peak,tau_ns)
% One series. Rows of S are wavelengths. Columns after wavelength are
% successive blocks of net spectra, one equal-sized block per row of P.
% P contains [Q in mol/L, CNA in micromol/L], reference first.
assert(size(P,2)==2 && size(P,1)>=6 && all(isfinite(P(:))), 'Check preparation rows.');
q=P(:,1); c=P(:,2); n=numel(q);
assert(q(1)==0 && all(q(2:end)>0) && numel(unique(q))>=6 && all(c>0),...
    'Use one leading reference and at least five distinct nonzero Q levels.');
r=(size(S,2)-1)/n;
assert(r>=5 && r==fix(r) && all(isfinite(S(:))), 'Need equal blocks of at least five complete spectra.');
x=S(:,1); F=S(:,2:end);
assert(all(diff(x)>0) && numel(window)==2 && x(1)<=window(1) && window(2)<=x(end) && ...
    peak>=window(1) && peak<=window(2) && isscalar(tau_ns) && isfinite(tau_ns) && tau_ns>0,...
    'Check grid, bounds, peak and lifetime.');
use=x>=window(1) & x<=window(2);
assert(nnz(use)>=3,'Need at least three channels in the window.');
xx=x(use); F=F(use,:); [~,ip]=min(abs(xx-peak));
out.bounds=[xx(1),xx(end)]; out.channel=xx(ip); out.q=q;
out.area=fitOne(trapz(xx,F,1));
out.peak=fitOne(F(ip,:));
    function z=fitOne(intensity)
        z.scans=reshape(intensity,r,n)'.*(c(1)./c);
        assert(all(z.scans(:)>0),'Nonpositive intensity. Inspect signal and blank.');
        z.I=mean(z.scans,2); z.sem=std(z.scans,0,2)/sqrt(r);
        z.ratio=z.I(1)./z.I(2:end);
        X=[ones(n-1,1) q(2:end)]; par=X\z.ratio;
        z.intercept=par(1); z.slope=par(2); z.residual=z.ratio-X*par;
        z.kq=z.slope/(tau_ns*1e-9);
        if z.slope<=0, warning('Slope is nonpositive. Recheck data and assumptions.'); end
    end
end

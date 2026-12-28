function r = s8fit(filename,guess,show)
% S8FIT  Fit two or four fluorescence dips, using only base MATLAB.
% r = s8fit('demo_T.csv',[2866 2874]); all frequencies in MHz.
% CSV must contain one independent voltage per calibrated frequency.
% The local covariance assumes iid constant-variance noise and a valid model.
if nargin < 3, show = true; end
assert(isfile(filename),'Choose an existing two-column CSV.');
fid=fopen(filename,'rt'); assert(fid>=0,'Cannot open file.');
cleanup=onCleanup(@() fclose(fid));
a=zeros(0,2);
while true
    line=fgetl(fid); if ~ischar(line), break; end
    cols=strsplit(line,',','CollapseDelimiters',false);
    assert(numel(cols)==2,'Use two numeric columns only. Remove headers in a copy.');
    v=str2double(cols);
    assert(isreal(v) && all(isfinite(v)),'Non-numeric row, missing value or header.');
    a(end+1,:)=v; %#ok<AGROW>
end
f=a(:,1); y=a(:,2); n=numel(y); g=guess(:); m=numel(g);
assert(any(m==[2 4]) && all(isfinite(g)) && isreal(g) && all(diff(g)>0),'Supply 2 or 4 increasing centers.');
assert(n>3*m+3 && all(diff(f)>0),'Check length, sweep direction and repeated frequency labels.');
assert(min(f)>2000 && max(f)<4000 && g(1)>min(f) && g(end)<max(f),'Check MHz units, range and seeds.');
assert(max(y)>min(y),'Flat signal.');
x=f-mean(f); step=median(diff(f)); width0=min(diff(g))/2;
% Seek center and width. Solve baseline, slope and dip depths by linear LS.
opts=optimset('MaxIter',5000,'MaxFunEvals',12000,'TolX',1e-8,'TolFun',1e-12,'Display','off');
best=Inf; fun=@(p) loss(p,g,f,x,y,width0);
for scale=[1 .53 1.9]
    p0=[ones(m,1)*.1;ones(m,1)*log(scale)];
    [p,val,flag]=fminsearch(fun,p0,opts);
    if flag>0 && val<best, best=val; sol=p; end
end
assert(best<1e20,'Fit failed. Check centers, signs, baseline and sweep range.');
[~,c,w,b,L]=loss(sol,g,f,x,y,width0);
fit=[ones(n,1),x,-L]*b; e=y-fit; A=b(3:end);
assert(all(A>0),'A fitted depth is nonpositive. Check polarity or use fewer components.');
% Derivatives of the predicted signal with respect to centers and widths
t=(f-c')./w';
J=[ones(n,1),x,-L,-8*L.^2.*t.*(A./w)',-8*L.^2.*t.^2.*(A./w)'];
[~,R]=qr(J,0); dof=n-size(J,2);
assert(rcond(R)>1e-12,'Ill-conditioned fit. Withhold unresolved estimates.');
V=(e'*e/dof)*(R\(R'\eye(size(R))));
idx=2+m+(1:m); C=V(idx,idx);
pairs=[1 m]; if m==4, pairs=[pairs;2 3]; end
H=zeros(2*size(pairs,1),m);
for j=1:size(pairs,1)
    H(2*j-1,pairs(j,:))=[.5 .5]; H(2*j,pairs(j,:))=[-1 1];
end
r.center=c; r.width=w; r.depth=A; r.centerCov=C; r.baseline=b(1:2);
r.pair=H*c; r.pairCov=H*C*H'; r.se=sqrt(diag(r.pairCov));
r.MHz=f; r.voltage=y; r.fit=fit; r.residual=e; r.rms=sqrt(mean(e.^2));
r.flag=any(diff(c)<(w(1:end-1)+w(2:end))/2) || any(w<3*step) ...
    || any(A<4*r.rms) || any(c-w<f(1) | c+w>f(end));
if r.flag, warning('Inspect overlap, sampling, contrast and sweep edges before reporting.'); end
if show
    fprintf('Centers and FWHM (MHz)\n'); fprintf('%12.5f %10.5f\n',[c w]')
    fprintf('Midpoint then separation, outer first. Value and local SE (MHz)\n'); fprintf('%12.5f %10.5f\n',[r.pair r.se]')
    figure('Color','w'); subplot(3,1,1:2);
    plot(f,y,'.','Color',[.10 .37 .52]); hold on
    plot(f,fit,'-','Color',[.79 .28 .10],'LineWidth',1.6)
    ylabel('Signal (V)'); title(filename,'Interpreter','none'); xlim([f(1) f(end)])
    subplot(3,1,3); plot(f,e,'.','Color',[.02 .42 .39]); hold on
    plot(f,zeros(size(f)),'k-'); ylabel('Residual (V)'); xlabel('Frequency (MHz)'); xlim([f(1) f(end)])
end
end

function [s,c,w,b,L]=loss(p,g,f,x,y,w0)
m=numel(g); c=g+w0*p(1:m); w=w0*exp(p(m+1:end));
if any(diff(c)<=0) || c(1)<=f(1) || c(end)>=f(end) || ...
        any(w<.5*median(diff(f))) || any(w>max(f)-min(f))
    s=1e25; return
end
L=1./(1+4*((f-c')./w').^2); X=[ones(size(x)),x,-L];
b=X\y; d=y-X*b; s=d'*d;
end

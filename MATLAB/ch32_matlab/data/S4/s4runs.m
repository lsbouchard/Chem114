function r=s4runs(P,A,show,chiAir)
% A is a chronological numeric matrix: run ID, current A, time s, mass g.
% Pass one accepted plateau per run and current, with constant level labels.
if nargin<3,show=true;end
if nargin<4,chiAir=0;end
nr=size(P,1)+2;
assert(size(A,2)==4&&isreal(A)&&all(isfinite(A(:))),'Use four finite numeric columns.')
assert(isequal(unique(A(:,1))',(0:nr-1))&&all(diff(A(:,1))>=0),'Runs must be numbered from 0 in acquisition order.')
I=unique(A(:,2))'; k=numel(I);
assert(k>=5&&I(1)==0,'Need zero and at least four matched nonzero levels.')
m=zeros(nr,k); sd=m; span=m; count=m; drift=m;
for i=1:nr
    L=A(A(:,1)==i-1,:);
    assert(isequal(unique(L(:,2))',I)&&all(diff(L(:,2))>=0),'Missing or unmatched level, or wrong direction.')
    for j=1:k
        Z=L(L(:,2)==I(j),:); t=Z(:,3); y=Z(:,4);
        assert(numel(y)>=3&&all(diff(t)>0),'Check trace duration, repeats and time order.')
        m(i,j)=mean(y); sd(i,j)=std(y); count(i,j)=numel(t);
        span(i,j)=t(end)-t(1); b=polyfit(t-t(1),y,1);drift(i,j)=b(1)*span(i,j);
    end
end
r=s4reduce(P,I,m,chiAir);
r.mean_g=m;r.sd_mg=sd*1000;r.span_s=span;r.count=count;r.drift_mg=drift*1000;
if any(span(:)<50),warning('At least one window is short. Inspect duration before reporting.');end
if show
    fprintf('Columns: current (A), K (N), repeat change (percent)\n')
    fprintf('%8.3f %12.5f %12.4f\n',[r.I;r.K;r.checkPercent])
    fprintf('Rows are unknowns in preparation order. Columns are nonzero levels.\n')
    fprintf('Volume susceptibility x 1e6\n');disp(r.chiV*1e6)
    fprintf('Molar susceptibility x 1e9 (m^3/mol)\n');disp(r.chiM*1e9)
    figure('Color','w')
    subplot(2,1,1);plot(r.I,r.K,'o-');xlabel('Current (A)');ylabel('Apparatus constant (N)')
    subplot(2,1,2);plot(r.I,1e6*r.chiV','o-');xlabel('Current (A)');ylabel('10^6 x volume susceptibility')
    legend(compose('Run %d',2:nr-2),'Location','eastoutside')
end
end

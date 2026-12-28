function D = coverage27(B,show)
% Profile intervals for a lifetime in ms. Column per experiment.
if nargin<1, B=10000; end
if nargin<2, show=true; end
assert(B>=1 && B==floor(B))
old=rng; undo=onCleanup(@()rng(old)); rng(226,'twister')
% @cov
t=(0:206)'*.5; sigma=.11; b=10;
Y=4.75*exp(-t/b)+sigma*randn(207,B);
F=conv2(eye(207),ones(9,1)/9,'valid');
L=chol(F*F','lower');
W={eye(207),3*F,L\F};
% @end
assert(norm(W{3}*W{3}'-eye(199),'fro')<1e-9)
grid=8:.01:12; tab=zeros(3,4); fits=zeros(B,3);
for i=1:3
    % @profile
    M=W{i}; u=M*ones(size(t)); u=u/norm(u);
    X=M*exp(-t./grid); X=X-u*(u'*X);
    X=X./sqrt(sum(X.^2,1));
    Z=M*Y; Z=Z-u*(u'*Z);
    gain=((X'*Z)/sigma).^2;
    [top,k]=max(gain,[],1);
    drop=top-gain(201,:);
    % @end
    assert(all(k>1 & k<numel(grid)),'Expand the lifetime grid')
    idx=k+(0:B-1)*numel(grid);
    left=gain(idx-1); right=gain(idx+1); curv=2*top-left-right;
    assert(all(curv>0))
    offset=(right-left)./(2*curv);
    fits(:,i)=(grid(k)+.01*offset)';
    drop=drop+.5*curv.*offset.^2;
    tab(i,:)=[mean(fits(:,i)) std(fits(:,i)) mean(.01*sqrt(2./curv)) ...
       mean(drop<=3.841459)];
end
disp('Mean, empirical SD, mean local SE (ms), profile coverage'); disp(tab)
D=struct('tab',tab,'fits',fits);
if show
    figure; bar(100*tab(:,4)); ylim([0 100]); ylabel('Coverage (%)')
    set(gca,'XTick',1:3,'XTickLabel',{'Raw','Naive','Covariance'})
end
end

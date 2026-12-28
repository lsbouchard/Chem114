d=station114('S6'); S=d.spectra; j=S(:,1)>=425 & S(:,1)<=525;
X=S(j,2:end)'; q=kron(d.q(:),ones(5,1)); pred=q;
for i=1:6
    test=(1:30)'>(i-1)*5 & (1:30)'<=5*i; tr=~test;
    mu=mean(X(tr,:)); A=X(tr,:)-mu; y=q(tr)-mean(q(tr));
    lambda=.001*sum(A(:).^2);
    w=A'*((A*A'+lambda*eye(sum(tr)))\y);
    pred(test)=mean(q(tr))+(X(test,:)-mu)*w;
end
disp([d.q(:) mean(reshape(pred,5,6),1)'])

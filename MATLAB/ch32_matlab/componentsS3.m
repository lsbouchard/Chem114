d=station114('S3'); Z=d.spectra;
X=(Z(:,10:16)-Z(:,3:9)-Z(:,2))';
A=X-mean(X,1); [U,S,V]=svd(A,'econ');
f=diag(S).^2/sum(diag(S).^2);
disp(f(1:3)'); disp(norm(A-U(:,1)*S(1,1)*V(:,1)','fro'))

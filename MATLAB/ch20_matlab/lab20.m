% Chem 114, Chapter 20. Run lab20 in a fresh workspace in ch20_matlab.
format long g
t = [0 .5 1 1.5 2 3 4 6 8]';
y = [1.310 .975 .772 .566 .481 .283 .222 .127 .120]';
s = .015;
for n = [5 9]
    tn = t(1:n); yn = y(1:n);
    [b,q,V,H,J,e] = rate20(tn,yn,s);
    u = sqrt(diag(V)); R = V./(u*u');
    disp('Fit, GN and observed standard errors, fixed-others rate SE')
    disp([b u sqrt(diag(H\eye(3)))]); disp(1/norm(J(:,2)))
    disp(q); disp(V); disp(R)
    assert(norm(J'*(e/s),inf)<1e-3 && all(eig(H)>0))
    X = @(k) [exp(-k*tn) ones(n,1)];
    Q = @(k) norm((yn-X(k)*(X(k)\yn))/s)^2;
    gap = @(k) Q(k)-q-3.841458820694;
    disp('Profile and local limits')
    disp([fzero(gap,[.1 b(2)]) fzero(gap,[b(2) 2])])
    disp(b(2)+[-1 1]*1.959963985*u(2))
    m = @(z) z(1)*exp(-z(2)*tn)+z(3);
    F = @(z) norm((yn-m(z))/s)^2/2;
    % Central differences in numerical units mV, s^-1, mV.
    D = eye(3)*1e-5; Hfd = zeros(3);
    for i = 1:3
        for j = 1:3
            a = D(:,i); c = D(:,j);
            Hfd(i,j) = (F(b+a+c)-F(b+a-c)-F(b-a+c)+F(b-a-c))/(4e-10);
        end
    end
    assert(norm(H-Hfd,'fro')/norm(H,'fro')<1e-6)
end
g = @(x) [exp(-b(2)*x) -b(1)*x*exp(-b(2)*x) 1];
for x = [0 1 2 8]
    d = g(x); w = d*V*d';
    disp([x b(1)*d(1)+b(3) sqrt(w) sqrt(w+s^2) sqrt(d*diag(diag(V))*d')])
end
% Information gain for one more independent reading.
times = (0:.01:8)'; U = zeros(size(times));
for i = 1:numel(times)
    d = g(times(i)); B = V-(V*d')*(d*V)/(s^2+d*V*d');
    U(i) = sqrt(B(2,2));
    assert(norm(B-((J'*J+d'*d/s^2)\eye(3)),'fro')<1e-12)
end
[best,i] = min(U);
disp('Time and updated SE'); disp([times(i) best U(1) U(end)])
% Linear example and Problem 201.
x = (0:4)'; z = [.15 .32 .57 .72 .99]';
D = [ones(5,1) x]; p = D\z;
disp([p' norm(z-D*p)^2])
x = [1 2 4]'; z = [2.10 2.32 4.44]';
D = [x.^2 x+2./x]; p = D\z;
disp(D'*D); disp(D'*z); disp([p' norm(z-D*p)^2])
disp(.04^2*((D'*D)\eye(2)))
figure
subplot(1,2,1); plot(t,y,'o',times,b(1)*exp(-b(2)*times)+b(3))
xlabel('Time (s)'); ylabel('Voltage (mV)')
subplot(1,2,2); plot(times,U)
xlabel('Extra reading time (s)'); ylabel('Updated standard error of rate (1/s)')

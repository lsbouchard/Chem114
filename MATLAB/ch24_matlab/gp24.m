% One step in a simulated instrument optimization. Maximize response.
x = [0;.24;.41;.87;1]; y = [.23;.69;.52;.76;.43];
z = linspace(0,1,501)';
kernel = @(a,b) .35^2*exp(-.5*((a-b')/.14).^2);
T = chol(kernel(x,x)+.03^2*eye(numel(x)),'lower');
W = T\kernel(x,z);
mu = .4+W'*(T\(y-.4));
sd = sqrt(max(0,.35^2-sum(W.^2,1)'));
d = mu-max(y); u = d./max(sd,eps);
ei = d.*(.5*erfc(-u/sqrt(2)))+sd.*exp(-u.^2/2)/sqrt(2*pi);
[~,j] = max(ei); [~,k] = max(mu);
disp([z(j) mu(j) sd(j) ei(j) z(k) mu(k)])
figure
subplot(2,1,1); plot(z,mu,z,mu+1.96*sd,'--',z,mu-1.96*sd,'--',x,y,'o')
ylabel('Signal')
subplot(2,1,2); plot(z,ei,z(j),ei(j),'o')
xlabel('Setting'); ylabel('Expected improvement')

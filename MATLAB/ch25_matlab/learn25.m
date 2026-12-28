% Base MATLAB. Fit a small tanh network to a simulated response.
rng(114,'twister')
x = linspace(-1,1,61)'; y = exp(-4*x.^2)+.04*randn(size(x));
u = mod((1:61)',3)~=0; v = ~u; n = sum(u);
p = [.8*randn(1,8) .1*randn(1,8) .2*randn(1,8) 0];
curve = zeros(2501,2);
for j = 1:2501
    [z,G] = net24(p,x,y,u);
    curve(j,:) = [mean((y(u)-z(u)).^2) mean((y(v)-z(v)).^2)];
    if j==1
        D = 1e-5*eye(numel(p)); fd = zeros(size(p));
        for i = 1:numel(p)
            zp = net24(p+D(i,:),x,y,u); zm = net24(p-D(i,:),x,y,u);
            fd(i) = (sum((zp(u)-y(u)).^2)-sum((zm(u)-y(u)).^2))/(4e-5*n);
        end
        disp(max(abs(fd-G))); assert(max(abs(fd-G))<1e-7)
        init = z;
    end
    if j<2501, p = p-.1*G; end
end
disp(curve([1 end],:))
figure; subplot(1,2,1); plot(x,y,'o',x,z); xlabel('Setting'); ylabel('Response')
subplot(1,2,2); semilogy(0:2500,curve); legend('Training','Validation')
xlabel('Updates'); ylabel('MSE')
function [z,G] = net24(p,x,y,u)
    H = tanh(x*p(1:8)+p(9:16)); w = p(17:24)';
    z = H*w+p(25); r = (z-y).*u/sum(u);
    delta = (r*w').*(1-H.^2);
    G = [x'*delta sum(delta,1) r'*H sum(r)];
end

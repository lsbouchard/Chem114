function out = signal26
rng(114,'twister')
fs = 100; t = (0:1000)'/fs;
e = randn(size(t)); u = 50+10*exp(-t/2)+e;
v = diff(u); tm = (t(1:end-1)+t(2:end))/2;
w = ones(9,1)/9;
avg = conv(u,w,'valid');
tc = t(5:end-4); tr = t(9:end);
assert(norm(avg-movmean(u,9,'Endpoints','discard'),inf)<1e-10)
disp([std(u) std(v)/sqrt(2) std(e)])
[f,P] = spectrum26(u-mean(u),fs,200,100);
[~,Pv] = spectrum26(v,fs,200,100);
spectrum26(e,fs,99,49);
F = 512; a = (0:1023)'/F;
sweep = cos(2*pi*(15*a+30*a.^2))+.2*randn(size(a));
[f1,~,t1,S1] = spectrum26(sweep,F,64,4);
[f2,~,t2,S2] = spectrum26(sweep,F,256,4);
% A piecewise detector level with a short weak pulse.
x = double(a>=.4 & a<1.5)+.45*(a>=.95 & a<.97);
noisy = x+.14*randn(size(a));
[den,h] = haar26(noisy,5,.14);
assert(norm(haar26(noisy,5,0)-noisy,inf)<1e-12)
disp([h sqrt(mean((noisy-x).^2)) sqrt(mean((den-x).^2))])
% Test both even and odd image dimensions.
[nx,ny] = meshgrid(1:192,1:129);
ref = double((nx-92).^2+(ny-65).^2<42^2);
ref(:,151:153) = .7;
im = ref+.16*randn(size(ref));
[m,n] = size(im);
[kx,ky] = meshgrid((-floor(n/2):ceil(n/2)-1)/n,...
                   (-floor(m/2):ceil(m/2)-1)/m);
K2 = kx.^2+ky.^2;
Z = fftshift(fft2(im));
mask = cat(3,K2<=.13^2,exp(-K2/(2*.09^2)));
filtered = zeros(m,n,2);
for j = 1:2
    tmp = ifft2(ifftshift(Z.*mask(:,:,j)));
    assert(max(abs(imag(tmp(:))))<1e-12)
    filtered(:,:,j) = real(tmp);
end
% Simulated phase-corrected complex NMR trace in seconds.
dt = .0005; time = (0:206)'*dt;
fid = 4.75*exp(-time/.010)+.11*(randn(207,1)+1i*randn(207,1));
Q = @(b) profile26(b,time,real(fid),.11*ones(size(time)));
b = fminbnd(Q,.001,.05,optimset('TolX',1e-12));
[chi,p] = Q(b);
fit = p(1)*exp(-time/b)+p(3);
lin = polyval(polyfit(time,real(fid),1),time);
sp = dt*fftshift(fft(fid,2048));
hz = (-1024:1023)'/(2048*dt);
disp('FID A, b, C, chi2, line chi2'); disp([p' chi norm((real(fid)-lin)/.11)^2])
out = struct('t',t,'u',u,'v',v,'tm',tm,'tc',tc,'tr',tr,'avg',avg,...
    'f',f,'P',P,'Pv',Pv,'a',a,'sweep',sweep,'f1',f1,'f2',f2,...
    't1',t1,'t2',t2,'S1',S1,'S2',S2,'x',x,'noisy',noisy,'den',den,...
    'ref',ref,'im',im,'filtered',filtered,'time',time,'fid',fid,...
    'fit',fit,'lin',lin,'sp',sp,'hz',hz,'p',p);
end

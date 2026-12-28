function [f,P,T,S] = spectrum26(x,fs,M,hop)
% One-sided Welch average and the individual window spectra.
assert(isreal(x) && iscolumn(x) && all(isfinite(x)) && fs>0)
assert(M>=4 && M==fix(M) && M<=numel(x) && hop==fix(hop) && hop>=1)
k = (0:M-1)';
w = .5-.5*cos(2*pi*k/M);
start = 1:hop:numel(x)-M+1;
blocks = x(k+start);
blocks = reshape(blocks,M,[]);
A = fft(w.*blocks,[],1);
f = (0:floor(M/2))'*fs/M;
S = abs(A(1:numel(f),:)).^2/(fs*sum(w.^2));
idx = 2:ceil(M/2);
S(idx,:) = 2*S(idx,:);
P = mean(S,2);
T = (start-1+(M-1)/2)/fs;
power = sum((w.*blocks).^2,1)/sum(w.^2);
assert(max(abs(sum(S,1)*fs/M-power))<1e-10*max(1,max(power)))
end

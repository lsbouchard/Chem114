function [best,B,H] = search19(method,f,lo,hi,N,seed,cfg)
% Row-wise objective. N counts evaluated points including initialization.
% B(j) = record after j evaluations. H = [trial coordinates, value, current].
rng(seed,'twister');
d = numel(lo); span = hi-lo;
assert(all(span>0) && N>=1 && N==floor(N))
if nargin<7, cfg = []; end
if strcmp(method,'sa')
    if isempty(cfg), cfg = [12 .999 .4]; end
    T = cfg(1); alpha = cfg(2); s = cfg(3);
    assert(T>0 && alpha>0 && alpha<=1 && s~=0)
    x = lo+span.*rand(1,d); fx = f(x);
    H = zeros(N,d+2); H(1,:) = [x fx fx];
    for j = 2:N
        if s>0, dx = s*randn(1,d);
        else, dx = -s*(2*rand(1,d)-1); end
        z = lo+span-abs(mod(x+dx-lo,2*span)-span);
        fz = f(z);
        u = rand;
        if fz<=fx || log(u)<-(fz-fx)/T
            x = z; fx = fz;
        end
        H(j,:) = [z fz fx];
        T = max(realmin,T*alpha);
    end
else
    swarm = strcmp(method,'pso');
    assert(swarm || strcmp(method,'ga'))
    if isempty(cfg)
        if swarm, cfg = [50 .7 1.5 1.5];
        else, cfg = [50 .8 .01]; end
    end
    m = cfg(1); assert(mod(N,m)==0)
    X = lo+span.*rand(m,d); Y = f(X);
    H = nan(N,d+2); H(1:m,1:d+1) = [X Y];
    V = zeros(m,d); P = X; L = Y;
    for j = m+1:m:N
        if swarm
            [~,i] = min(L); G = P(i,:);
            V = cfg(2)*V + cfg(3)*rand(m,d).*(P-X) ...
                + cfg(4)*rand(m,d).*(G-X);
            Z = X+V; X = min(hi,max(lo,Z));
            V(X~=Z) = 0;
        else
            % Two independent size-two tournaments per child.
            a = randi(m,2*m,1); b = randi(m,2*m,1);
            win = Y(b)<Y(a); a(win) = b(win);
            A = X(a(1:m),:); D = X(a(m+1:end),:);
            mix = rand(m,1)<cfg(2);
            Z = A+mix.*(1.5*rand(m,d)-.25).*(D-A);
            flip = rand(m,d)<cfg(3);
            fresh = lo+span.*rand(m,d);
            Z(flip) = fresh(flip);
            X = min(hi,max(lo,Z));
        end
        Y = f(X);
        H(j:j+m-1,1:d+1) = [X Y];
        if swarm
            win = Y<L; L(win) = Y(win); P(win,:) = X(win,:);
        end
    end
end
assert(all(isfinite(H(:,d+1))))
B = cummin(H(:,d+1));
[~,i] = min(H(:,d+1)); best = H(i,1:d);
end

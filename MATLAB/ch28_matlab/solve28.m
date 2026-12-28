function [p,L,info] = solve28(fun,p,method,lo,hi)
% Unconstrained steps with a domain guard, not a bound-constrained solver.
% fun(p) returns scaled residuals, their Jacobian and (for Newton)
% the Hessian of half chi-square. Columns of L: p', chi2, score.
assert(any(strcmp(method,{'sd','gn','newton','lev','lm'})))
assert(iscolumn(p) && isequal(size(p),size(lo),size(hi)))
inside = @(x) all(isfinite(x) & x>lo & x<hi);
assert(inside(p))
damped = any(strcmp(method,{'lev','lm'}));
lambda = .001; k = 0; calls = 1; rejects = 0; fallback = 0;
status = 'limit'; L = zeros(2001,numel(p)+2);
[r,J] = fun(p);
while true
    assert(iscolumn(r) && isequal(size(J),[numel(r) numel(p)]))
    assert(all(isfinite([J(:);r])))
    g = J'*r; scale = vecnorm(J)';
    chi = r'*r;
    score = norm(g./max(scale,eps),inf);
    L(k+1,:) = [p' chi score];
    if rank(J)<numel(p), status = 'rank'; break, end
    if score<1e-6, status = 'converged'; break, end
    if k>=2000, break, end
    if strcmp(method,'sd')
        z = -g./scale.^2;
        step = z*(-g'*z)/norm(J*z)^2;
    elseif strcmp(method,'gn')
        step = J\(-r);
    elseif strcmp(method,'newton')
        [~,~,H] = fun(p); calls = calls+1;
        [~,bad] = chol(H);
        if bad || rcond(H)<1e-13
            step = J\(-r); fallback = fallback+1;
        else
            step = H\(-g);
        end
    end
    accepted = false;
    for j = 1:40
        if damped
            D = eye(numel(p));
            if strcmp(method,'lm'), D = diag(scale); end
            step = [J;sqrt(lambda)*D]\[-r;zeros(numel(p),1)];
        end
        trial = p+step;
        if inside(trial)
            [rt,Jt] = fun(trial); calls = calls+1;
            if all(isfinite([rt;Jt(:)])) && rt'*rt<chi
                p = trial; r = rt; J = Jt; k = k+1;
                if damped, lambda = max(lambda/10,1e-14); end
                accepted = true; break
            end
        end
        rejects = rejects+1;
        if damped, lambda = lambda*10; else, step = step/2; end
    end
    if ~accepted, status = 'stalled'; break, end
end
L = L(1:k+1,:);
info = struct('status',status,'steps',k,'calls',calls,...
    'rejects',rejects,'fallback',fallback,'chi2',chi);
end

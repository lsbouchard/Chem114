function [C,D,F] = lab26(show)
% Run lab26(false) to suppress plots.
if nargin==0, show = true; end
previous = rng;
restore = onCleanup(@() rng(previous));
C = basics26;
D = signal26;
F = walk26;
assert(numel(D.fit)==numel(D.time) && all(isfinite(D.fit(:))))
assert(abs(sum(F.p)-1)<1e-8)
if show, plots26(C,D,F), end
disp('Chapter 26 numerical checks passed.')
end

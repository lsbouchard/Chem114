function [A,B,E,G,H] = lab28(show)
% In the directory containing these files, run lab28 or lab28(false).
% Fixed seeds reproduce the chapter. No extra toolboxes or data files.
if nargin==0, show = true; end
previous = rng;
restore = onCleanup(@() rng(previous));
A = line28;
B = fit28;
E = zeros28;
G = explore28;
H = osc28;
assert(all(B.se>0) && B.ci(1)<B.p(2) && B.ci(2)>B.p(2))
if exist('OCTAVE_VERSION','builtin')
    % Octave's seeded normal sample is different from MATLAB's.
    assert(abs(B.q-113.71)<.02 && abs(B.p(2)-1.9807)<.001)
    assert(abs(H.q-111.7501)<.01)
else
    assert(abs(B.q-89.1798575453)<1e-6)
assert(abs(B.p(2)-2.095427)<1e-5)
assert(abs(H.q-87.997)<.01)
end
assert(all(diff(G.Bg)<=0))
if show, plots28(A,B,E,G,H), end
disp('Chapter 28 numerical checks passed.')
end

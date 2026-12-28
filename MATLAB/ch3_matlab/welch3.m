function [x,y,out] = welch3
% Independent classes. The rows place observations side by side for storage.
% Columns of scores are 2016 and 2017. The reported change is 2017 minus 2016.
scores = [
40.311 59.378;  50.885 58.948;  26.620 53.712;  50.895 66.175;  52.107 48.814;
33.386 102.006;  45.143 57.506;  44.827 67.778;  36.447 90.976;  58.384 83.537;
44.142 54.660;  29.997 78.838;  50.506 66.991;  26.660 72.627;  50.539 50.505;
65.631 39.713;  34.107 31.859;  63.251 37.362;  49.376 40.335;  37.568 40.340;
41.066 61.877;  31.045 20.175;  32.622 57.768;  29.302 19.464;  39.806 47.480;
47.051 46.731;  39.684 31.766;  59.843 72.032;  37.166 60.673;  54.394 58.682;
42.322 17.570;  25.157 39.408;  56.967 48.005;  33.532 51.911;  42.399 72.354;
50.752 45.646;  38.825 41.096;  50.783 78.559;  33.627 34.235;  40.042 56.195;
30.730 71.654;  41.838 31.092;  51.961 46.742;  34.030 35.143;  47.231 74.103;
28.777 19.959;  35.716 52.754;  39.746 84.157;  34.816 39.269;  21.915 50.013];
x = scores(:,2); y = scores(:,1);
nx = numel(x); ny = numel(y);
d = mean(x)-mean(y);
vx = var(x)/nx; vy = var(y)/ny;
se = sqrt(vx+vy);
nu = (vx+vy)^2/(vx^2/(nx-1)+vy^2/(ny-1));
t = d/se;
% Two-sided Student tail, evaluated without a toolbox.
tail = @(u) betainc(nu/(nu+u^2),nu/2,0.5);
p = tail(t);
critical = fzero(@(u) tail(u)-0.05,[0 20]);
ci = d+[-1;1]*critical*se;
out = struct('change',d,'se',se,'t',t,'df',nu,'p',p,'ci',ci);
if nargout==0, disp(out), end
end

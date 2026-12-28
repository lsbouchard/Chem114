% Reuse the station uncertainty calculation with paired fit errors.
old=rng; rng(114,'twister')
home4=fullfile(fileparts(mfilename('fullpath')),'data','C4');
oldpath=path; addpath(home4,'-begin')
P=dlmread(fullfile(home4,'demo_runs.csv'),',');
T=dlmread(fullfile(home4,'demo_traces.csv'),',');
F=cell(8,1);
for j=1:8
    F{j}=c4fit(T(:,1),T(:,1+j),P(j,5:6),P(j,4),.046);
end
sd=[.15 .15 .003 .004 .015];
out=c4uncert(P,F,[174 -3],[.02 .4],7.4e-7,50,sd,5000);
disp(out.pct); disp(out.invalid)
path(oldpath); rng(old)
assert(out.pct(1,3)<48 && out.pct(3,3)>48)


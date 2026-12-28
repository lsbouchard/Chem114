function [nu,grid]=s2pick(a,rows)
% A three-point quadratic estimate for resolved transmission minima.
% a is the numeric [wavenumber,transmission] matrix. rows are MATLAB indices.
% Inspect the original trace for blends, baseline slopes and saturation.
i=rows(:); x=a(:,1); y=a(:,2);
assert(size(a,2)==2 && isreal(a) && all(isfinite(a(:))) && all(diff(x)>0),'Use a finite increasing two-column spectrum.')
assert(~isempty(i)&&all(i==fix(i)&i>1&i<numel(x))&&numel(unique(i))==numel(i),'Use distinct interior row numbers.')
assert(all(y(i)<y(i-1)&y(i)<y(i+1)),'Pick strict local minima in transmission.')
grid=x(i); nu=grid;
for j=1:numel(i)
    k=i(j)+(-1:1); z=x(k)-grid(j); p=polyfit(z,y(k),2);
    nu(j)=grid(j)-p(2)/(2*p(1));
end
end

function [E,I] = cvread(file,cycle)
%CVREAD Read a two-column V/A text export in acquisition order.
% Pass a 1-based series index. Also accepts one headerless numeric cycle.
% A new file format or units require an explicit, separately checked import.
if nargin<2, cycle=1; end
validateattributes(cycle,{'double'},{'scalar','positive','integer','finite'});
fid = fopen(file,'rb');
assert(fid>=0,'Cannot open %s',file);
closeFile = onCleanup(@() fclose(fid));
s = char(fread(fid,Inf,'*uint8').');
s(s==0) = [];
lines = regexp(s,'\r\n|\n|\r','split');
rows = zeros(numel(lines),2);
k = 0; n = 0;
for j = 1:numel(lines)
    line = strtrim(lines{j});
    if isempty(line), continue; end
    if ~isempty(regexpi(line,'^Series:\s*Cycle\s*#\d+\s*$','once'))
        k=k+1;
        continue
    end
    if k==0, k=1; end
    if k~=cycle, continue; end
    v = str2double(regexp(line,'[\s,]+','split'));
    assert(numel(v)==2 && isreal(v) && all(isfinite(v)), ...
        'Check line %d. Need exactly two numeric columns, V and A.',j);
    n=n+1; rows(n,:)=v;
end
assert(n>=3,'Series missing or too short. Check cycle number and export.');
E=rows(1:n,1); I=rows(1:n,2);
end

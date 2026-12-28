d=station114('CV'); [~,k]=min(d.E);
% Is a voltage-only prediction identifiable?
v=round(d.E*100); a=unique(v(1:k)); b=unique(v(k+1:end));
shared=intersect(a,b); disp([numel(a) numel(b) numel(shared)])
% Ideal balanced evaluation on the shared bins
truth=[ones(size(shared));zeros(size(shared))];
guess=repmat(double(shared>median(shared)),2,1);
disp(mean(guess==truth))

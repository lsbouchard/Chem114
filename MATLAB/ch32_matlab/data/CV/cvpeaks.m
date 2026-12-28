function p = cvpeaks(E,I,polarity,region,cBase,aBase)
%CVPEAKS Candidate peaks on a single high-low-high scan with linear baselines.
% E in V, I in A. polarity is +1 if reduction positive, -1 if negative.
% Windows [low high] in V. Plot and inspect for artifacts and baseline bias.
validateattributes(E,{'numeric'},{'vector','real','finite'});
validateattributes(I,{'numeric'},{'vector','real','finite','numel',numel(E)});
assert(isscalar(polarity) && any(polarity==[-1 1]),'Specify current sign as +1 or -1.');
E=E(:); y=I(:)*polarity*1e6;
[~,k]=min(E);
assert(k>2 && k<numel(E)-1 && all(diff(E(1:k))<=0) && all(diff(E(k:end))>=0), ...
    'Select one complete high-low-high cycle in acquisition order.');
for w={region,cBase,aBase}
    validateattributes(w{1},{'numeric'},{'real','finite','numel',2,'increasing'});
end
assert(cBase(1)>region(2) && aBase(2)<region(1),'Use separate pre-wave regions.');
[p.Epc_V,p.Pc_uA,p.cLine]=one(E(1:k),y(1:k),region,cBase,1);
[p.Epa_V,p.Pa_uA,p.aLine]=one(E(k:end),y(k:end),region,aBase,-1);
p.split_mV=1000*(p.Epa_V-p.Epc_V);
p.mid_V=(p.Epa_V+p.Epc_V)/2;
p.ratio=p.Pa_uA/p.Pc_uA;
end
function [Ep,P,line]=one(x,y,win,bg,sgn)
mask=x>=bg(1) & x<=bg(2);
assert(numel(unique(x(mask)))>=4,'Too few baseline potentials.');
line=polyfit(x(mask),y(mask),1);
idx=find(x>=win(1) & x<=win(2));
assert(numel(idx)>=5,'Too few potentials in peak region.');
[P,j]=max(sgn*(y(idx)-polyval(line,x(idx))));
assert(P>0 && j>1 && j<numel(idx),'Check sign and windows. No interior peak.');
Ep=x(idx(j));
end

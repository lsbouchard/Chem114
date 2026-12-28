function g = cvstep(t,i,window,A,c_mM,mode)
%CVSTEP Timed potential step only. Supply t in seconds from polarization,
% cathodic-positive blank-corrected uA, window in s, area cm^2 and bulk mM.
% Only the user can confirm physical step conditions and valid fit interval.
assert(nargin==6 && strcmp(mode,'step'),'Requires an independently timed step.');
validateattributes(t,{'numeric'},{'real','finite','vector','increasing','nonnegative'});
validateattributes(i,{'numeric'},{'real','finite','vector','numel',numel(t)});
validateattributes(window,{'numeric'},{'numel',2,'positive','finite','real','increasing'});
for w={A,c_mM}
    validateattributes(w{1},{'numeric'},{'scalar','real','finite','positive'});
end
t=t(:); i=i(:); keep=(t>=window(1) & t<=window(2));
assert(nnz(keep)>=4,'Fit window must contain at least four positive times.');
g=cvline(1./sqrt(t(keep)),i(keep));
assert(g.slope>0,'Check polarity, timing and window. Nonpositive slope.');
g.time_s=t(keep);
g.D=pi*(g.slope/(96485.33*A*c_mM))^2;
end

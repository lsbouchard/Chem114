function [mu,n]=s4moment(chiPara,T)
% Only for a resolved positive molar Curie component (SI, K).
assert(isscalar(chiPara)&&isreal(chiPara)&&isfinite(chiPara)&&chiPara>0,'Need a resolved positive paramagnetic term.')
assert(isscalar(T)&&isreal(T)&&isfinite(T)&&T>0,'Temperature must be in kelvin.')
mu=sqrt(3*1.380649e-23*T*chiPara/(4*pi*1e-7*6.02214076e23))/9.2740101e-24;
n=sqrt(1+mu^2)-1;
end

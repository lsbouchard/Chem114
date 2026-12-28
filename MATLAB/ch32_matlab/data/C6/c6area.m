function [A,B]=c6area(dims,rho)
% [outer diameter, bore diameter, thickness] in mm. A in cm^2, B in cm/mg.
validateattributes(dims,{'numeric'},{'real','finite','positive','vector','numel',3})
validateattributes(rho,{'numeric'},{'real','finite','positive','scalar'})
D=dims(1)/10; d=dims(2)/10; h=dims(3)/10;
assert(D>d,'Outer diameter must exceed the bore diameter.')
A=pi*(D+d)*((D-d)/2+h);
B=1e-3*143.091/(15.999*rho*A);
end

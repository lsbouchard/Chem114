function [z,s]=t4example(id)
%T4EXAMPLE Synthetic T4 measurements and reference data at 20 deg C.
% For your work replace EVERY instrument, temperature and material field.
id=char(id);
k=find(strcmp(id,{'CB','ortho','meta'}),1);
assert(~isempty(k),'Choose CB, ortho or meta.');
z=dlmread(fullfile(fileparts(mfilename('fullpath')),[id '.csv']),',',1,0);
s.T=293.15;                 % K
s.M1=84.16;                 % g/mol
s.rho1=0.7785;              % g/mL
s.e1=2.023;                 % pure solvent reference, not fitted intercept
s.dry=[102 166];            % [cell 1, active cell], pF
s.solvent=[104 233];        % [cell 1, active cell], pF
s.blank=104;                % reused liquid reference, pF or one per row
s.V=2.000;                  % mL per independent density transfer
p=[112.56 1.1058 1.524;147.00 1.3059 1.551;147.00 1.2884 1.546];
s.M2=p(k,1); s.rho2=p(k,2); s.nD=p(k,3);
end

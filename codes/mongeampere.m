function [j,g,H] = mongeampere(rhotheta,D)
%MongeAmpere - computation of j and Jacobian
%   Detailed explanation goes here


%
% For now we need to assume that d11, d12, and d22 are constants
%

f   = 1;
d11 = D(1,1); d22 = d(2,2); d12 = D(1,2);

rho   = rhotheta(1);
theta = rhotheta(2);

t1 = 2*rho;
t2 = 2*theta;

cosh2rho = cosh(t1);
sinh2rho = sinh(t1);
cosh2theta = cosh(t2);
sinh2theta = sinh(t2);

term1 = (sqrt(f)/2)*(cosh2rho*cosh2theta + cosh2rho + cosh2theta - 1);
term2 = (d11*exp(rho) + d22*exp(-rho))*cosh(theta);
term3 = 2*d12*sinh(theta);

j = term1 - term2 - term3;

%
% Now the Jacobian
%

dt3 = (d11*exp(rho) - d22*exp(-rho));
dt4 = (d11*exp(rho) + d22*exp(-rho));

g(1) = sqrt(f)*(1 + cosh2theta)*sinh2rho - dt3*cosh(theta);
g(2) = sqrt(f)*(1 + cosh2rho)*sinh2theta - dt4*sinh(theta) - 2*d12*cosh(theta);

%
% Hessian
%
f1  = 2*sqrt(f);
H(1,1) = f1 * cosh2rho*(1+cosh2theta) - term2;
H(1,2) = f1 * sinh2rho*sinh2theta - dt3*sinh(theta);
H(2,1) = H(1,2);
H(2,2) = f1 * cosh2theta*(1+cosh2rho) - term2 - term3;

end


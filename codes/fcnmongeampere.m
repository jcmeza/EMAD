function j = fcnmongeampere(R, T, D)
%MongeAmpere - computation of j and Jacobian
%   Detailed explanation goes here


%
%
%

f   = 1;
d11 = D(1,1); d22 = D(2,2); d12 = D(1,2);

rho   = R;
theta = T;

t1 = 2*rho;
t2 = 2*theta;

cosh2rho = cosh(t1);
cosh2theta = cosh(t2);

term1 = (sqrt(f)/2)*(cosh2rho*cosh2theta + cosh2rho + cosh2theta - 1);
term2 = (d11*exp(rho) + d22*exp(-rho))*cosh(theta);
term3 = 2*d12*sinh(theta);

j = term1 - term2 - term3;


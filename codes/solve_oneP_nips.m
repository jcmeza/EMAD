function [p] = solve_oneP_nips(prob, x0, i, j, m, iNewton)
% SOLVE_ONEP Computes the solution for the tensor P at one grid point (i,j)
%
%   p = solve_oneP(i,j,m,prob)
%
%   Inputs:
%       prob      structure containing function handles for test problem to solve
%       x0        initial guess
%       i,j       index of grid point where optimization should be done at
%       m         number of grid points in discretization
%       iNewton   use Newton's method if = 1, otherwise use QN/BFGS
%
%   Outputs:
%       p         2x2 matrix corresponding to the (i,j) point in the (mxm) grid        
%
%   J.C. Meza (JCMeza@lbl.gov)  2/10/2010
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%
% Check input arguments for consistency
%
if nargin < 3
    m       = 32; %  number of grid points
end
if (i < 2 || i > m)
    error('index i must not be on the boundary');
end
if (j < 2 || j > m)
    error('index j must not be on the boundary');
end


%%
%
% 1. Initialize the function psi by first solving one Poisson equation
%
stencil = 5;
[psi,xmesh,ymesh] = initPsi(prob,m,stencil);

%%
% 2. Construct one D2psi (Hessian) matrix at given grid point, 
%    N.B. D2psi is *NOT* the Laplacian!
%
[D11,D12,D22] = computeHess(psi,xmesh,ymesh);
[D] = constructDij(D11,D12,D22,i,j);

%%
% 3. Solve for p in the (rho,theta) formulation, which needs
%    an initial rho,theta, and D
%   
%
rhotheta0 = x0';
[xsol,fsol,grad,hessian] = solve_RT_nips(rhotheta0,D,iNewton);

%%
% 4. Construct p from the solution to the minimization solution
%
% Need to fix f!!!!
f     = 1;  % constant for now; really should reflect f(x) for specified prob.

sqrtf = sqrt(f);
rho   = xsol(1);
theta = xsol(2);

q1    = sqrtf*exp(rho)*cosh(theta);
q2    = sqrtf*exp(-rho)*cosh(theta);
q3    = sqrtf*sinh(theta);

p(1,1) = q1;
p(1,2) = q2;
p(2,1) = q2;
p(2,2) = q3;

end



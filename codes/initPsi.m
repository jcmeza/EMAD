function [psi,xmesh,ymesh] = initPsi(prob, m, stencil)
% INITPSI   Compute the initial psi used in solution of EMAD
%
% [psi,xmesh,ymesh] = initPsi(prob,m)
%  
%   Input
%       prob    structure containing function handles for test problem to solve
%       m       number of grid points in discretization
%
%   Output
%       psi     solution to Poisson equation on (NxN) grid; N = m+1        
%       xmesh   NxN matrix of x grid points (useful for plotting)
%       ymesh   NxN matrix of y grid points (useful for plotting)
%
%   Written by:  J.C. Meza (JCMeza@lbl.gov) 2/10/2010
%

%%
%
% Check input arguments for consistency
%

if nargin < 2
    m       = 32; %  default number of grid points
end
if (m < 2)
    error('number of grid points must be 2 or greater');
end
if nargin < 3
    stencil = 5; %  default 5-pt. stencil. Other good values are 9, 10
end

endpt   = 1;  %  solve Poisson on unit square, i.e. [0,endpt] x [0,endpt]

%% Compute solution to Poisson problem
%
[psi,xmesh,ymesh] = solvePoisson(prob,m,endpt,stencil);

end

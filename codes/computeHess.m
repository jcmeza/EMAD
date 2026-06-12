function [Dh11,Dh12,Dh22] = computeHess(psi,xmesh,ymesh)
% COMPUTEHESS Compute Hessian of psi defined on grid specified by xmesh,ymesh
%
%   Usage
%       [Dh11,Dh12,Dh22] = computeHess(psi,xmesh,ymesh)
%
%   Input
%       psi    Input function whose second derivative we're seeking
%       xmesh  x coordinates for mesh, assumed to be (m+1 x m+1)
%       ymesh  y coordinates for mesh, assumed to be (m+1 x m+1)
%
%   Output consists of 3 matrices containing the components corresponding 
%       to the D11, D12, and D22 components of the matrix D denoting the second
%       derivative of the input function psi
%
%   Assume psi is coming from the solution of a Poisson solver that has 
%   been discretized on a grid given by xmesh, ymesh, e.g.
%   [usol,xmesh,ymesh] = solvePoisson(@DeanGlow1,@DeanGlow1BC,m,endpt,stencil);
%   or from the computation of the exact solution, e.g. psiexact(iprob,m)
%
%   JCMeza@lbl.gov  2/21/2010
%

%% Initialization
[n,p] = size(psi);

if n ~= p
    error('psi must be a square matrix');
end

% Set iplot to 1 if you want to see plots of the functions

iplot = 0;

xh  = xmesh(1,:);
h   = xh(2)-xh(1);
hsq = h^2;

%% Compute Derivatives using Matlab built-in function gradient

% Don't think this is working correctly
% I probably just don't understand how the gradient function is working
% Compute first derivative
%[fx,fy] = gradient(psi,h,h);
%
% Compute second derivatives
%[Dxx,Dxy] = gradient(fx,h,h)
%[fxy,Dyy] = gradient(fy,h,h);
%
%% Alternate formulation
% Using equations 5.12-5.14 from Dean and Glowinski 2006

% Preallocate for speed
D11 = zeros(n,n);
D22 = zeros(n,n);
D12 = zeros(n,n);

for i=2:n-1
    for j=2:n-1
        D11(i,j) = (psi(i+1,j) + psi(i-1,j) - 2*psi(i,j))/hsq;
        D22(i,j) = (psi(i,j+1) + psi(i,j-1) - 2*psi(i,j))/hsq;
        D12(i,j) = (psi(i+1,j+1) + psi(i-1,j-1) + 2*psi(i,j))/(2*hsq) - ...
            (psi(i+1,j) + psi(i-1,j) + psi(i,j+1) + psi(i,j-1))/(2*hsq);
    end
end
%%
% Compute difference between 2 approches
%t1 = norm(D11-Dxx)
%t2 = norm(D22-Dyy)
%t3 = norm(D12-Dxy)


%%
% Now pick off the interior points from the mesh
%
Dh11 = D11(2:n-1,2:n-1)';
Dh12 = D12(2:n-1,2:n-1)';
Dh22 = D22(2:n-1,2:n-1)';


%% Plot results
if iplot 
    figure
    subplot(2,2,1), mesh(xmesh,ymesh,psi);
    subplot(2,2,2), mesh(xmesh,ymesh,D11);
    subplot(2,2,3), mesh(xmesh,ymesh,D12);
    subplot(2,2,4), mesh(xmesh,ymesh,D22);
end
end
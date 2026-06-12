function [usol,xmesh,ymesh] = solvePoisson(prob, m, endpt, N)
% SOLVEPOISSON Use Fast Poisson solver to solve 1 Poisson eqn on unit sq.
%
%   [usol,xmesh,ymesh] = solvePoisson(prob, m, endpt,N)
%
%   Inputs
%       prob is a structure that should have 3 components
%           prob.name = string containing name of the test problem to solve
%           prob.func = function handle for r.h.s of Poisson equation
%           prob.BC   = function handle for specifying the boundary conditions
%
%       m refinement of mesh (e.g. 32, 64, 128, etc.)  
%           Note that x and y are discretized in the same manner.
%       endpt = the endpoint of x and y, i.e., 0<x,y<endpt
%
%       N the scheme you wish to use.  For the 5-point scheme, N = 5,
%           for the 9-point scheme, N = 9, 
%           and for the modified 9-point scheme, N=10.
%
%   Outputs
%
%       usol  solution at the grid points specified by xmesh, ymesh
%       xmesh matrix containing the mesh points specifying the x coordinates
%       ymesh matrix containing the mesh points specifying the y coordinates
%
%
%   Original version written by M. Harper Langston - 5/10/00
%   harper@cims.nyu.edu
%
%   Modified by J.C. Meza (JCMeza@lbl.gov)  2/10/10
%
%   Added output variable usol, xmesh, ymesh
%   Passed ffunc and gfunc as arguments to avoid having to edit the ffunc and
%   Form_Boundary files.
%
%
%   Fast poisson solver implementation in a SQUARE with CONTINUOUS DIRICHLET BNDRY CONDS.
%   This file requires quite a few additional files:
%
%   Helper functions
%
%   Form_Right.m -  returns the right-hand side of the problem, given the boundary conditions
%                   and the vector, f.  The result, b, incorporates boundary correction
%   Modified_Right.m - Called in Form_Right.m, for the modified-nine-point scheme.
%                   This returns the matrix, B, which multiplies f(x,y)
%   Form_Gamma.m - Forms the block matrix, Gamma, the block (tridiagonal) matrix of e-values.
%                   It does this by forming Q and then diagonalizing each block in A.
%                   It's important to note that Q is orthogonal such that inv(Q) = Q;
%                   This makes computation faster when we need it.
%   Sparse_Solve.m - Solves Ax = b according to A's sparsity
%   SineTransform - Last, but not least, Transform.m contains the call to the 
%                   discrete fourier transform, and implements a fast sine transform
%                   by looking only at the imaginary part, up to a scaling factor.
%                   This is used to quickly compute y = Q*b and u = Q*y where the
%                   eigenvector-columns of Q are already known
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Initialization
%
% If you want to see a plot of the solution automatically set to 1
%
iplot = 1;
%
% Get function handles for the R.H.S of E-MAD problem and BC
%
name  = prob.name;
ffunc = prob.func;
gfunc = prob.BC;

% Calculation of h and x,y, depending on endpt
h1 = endpt/(m+1);  h2 = endpt/(m+1);
x  = 0:h1:endpt;    y = 0:h2:endpt;
[xmesh,ymesh] = meshgrid(x,y);

%% Generate f (RHS of Poisson eqn.) and g (Boundary Conditions)
% The right hand side, f, of the Poisson eqn. is computed by function handle ffunc
f = ffunc(xmesh,ymesh);

% The boundary conditions, gbot, gtop, gleft and gright are computed by
% the function handle gfunc.  
% Here, gb = bottom bndry cond. (u(x,0)), gt the top one (u(x,endpt)),
% gr the right one (u(endpt,y)), and gl the left one (u(0,y)).
% JCM: N.B. Formerly these were specified in Form_Boundary.m  
%

[gb,gt,gl,gr] = gfunc(x,y);

% Form_Right.m forms the right hand side of the problem, b
[Gam] = Form_Gamma(m,N);
b     = Form_Right(m,h1,f,gb,gt,gl,gr,N);

%% Call the DF sine Transform routine for speed:
c = SineTransform(m,b)';

% Having formed c, rearrange rows into columns, so have to convert c to
% matrix format.  Only takes O(m) time which is negligible
cnew = zeros(m,m);
for j = 1:m
   cnew(1:m,j) = c((j-1)*m + 1:(j-1)*m + m);
end
c = cnew';   c = c(:);

%% Now, since Gamma is tridiagonal, with bandwidth 1, 
% using Sparse_Solve is cheap, costing O(m^2) time
% JCM: N.B.  Replaced Band_Solve with this new version of solver

t = Sparse_Solve(Gam,c);

% The resulting vector t must be rearranged back so columns are rows: O(m)
tnew = zeros(m,m);
for j = 1:m
   tnew(1:m,j) = t((j-1)*m + 1:(j-1)*m + m);
end
t = tnew';   t = t(:);

%% Call the DF sine Transform routine to get the final result,u:
u = SineTransform(m,t)';

% Form a mesh of the u vector by putting it back into matrix format. 
% Takes O(m)

usol = zeros(m,m);
for j = 1:m
   usol(1:m,j) = u((j-1)*m + 1:(j-1)*m + m);
end

usol = [gb(2:length(gt)-1);usol;gt(2:length(gb)-1)];
usol = [gl',usol,gr'];

%% If desired plot the solution
%
if (iplot)
    figure(1);
    subplot(1,2,1), surf(xmesh,ymesh,usol);
    xlabel('x'); ylabel('y'); zlabel('Computed Solution, \psi')
    title(['Problem: ', name]);
end
end

%%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%
% Fast sine transform for poisson.m.  Only need one since our Q matrix is orthogonal
function s = SineTransform(m,p)
const = -sqrt(2/(m+1));
for k = 1:m
   % Take the kth vector from the long vector, p, and set it to q.
   q = p((k-1)*m +1:k*m);
   % Take the 2*m +2 fft of [0;q]
   w = const*(fft([0;q],2*m+2));
   % Take imaginary part of w and throw away the first element and last m+1 elements.
   s((k-1)*m +1:k*m) = imag(w(2:m+1));
end
%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%
end
function [x] = Sparse_Solve(A,b)
% SPARSE_SOLVE Solve Ax=b, where A is sparse, called by solvePoisson
%
% x = Sparse_Solve(A,b)
%
% Revision to the original Band_solver to take advantag of new Matlab
% sparse utility functions. In particular, no need to explicitly find the
% band structure or do our own factorization.
% We do assume that A comes from a F.D. discretization, e.g. 5-pt stencil
% 
% Written by J.C. Meza - 2/11/10
% JCMeza@lbl.gov

%%
[m,n] = size(A);

if m~=n
   error('Matrix not square') % Need square matrix
end

[i,j,v] = find(A);
SpA     = sparse(i,j,v,m,n);
x       = SpA\b;
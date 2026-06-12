% Boundary conditions for poisson.m
% 
% Form the boundaries of the Dirichlet problem in a box.
% Here gb = bottom condition, gl = left cond., gr = right, gt = top.
% Used in poisson.m.  BOUNDARY CONDITIONS MUST BE CONTINUOUS
% make sure that if any of them are zero, that they are the length of x.
function [gb,gt,gl,gr] = tstfcn1BC(x,y)
% gb is for u(x,0)
% gt is for u(x,endpoint)
% gl is for u(0,y)
% gr is for u(endpoint,y)
%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%

gb = zeros(size(x));
gt = 1./((1+x).^2 + 1);
gl = y./(1+y.^2);
gr = y./(4+y.^2);
%
% Written by J.C. Meza - 2/10/10
% JCMeza@lbl.gov

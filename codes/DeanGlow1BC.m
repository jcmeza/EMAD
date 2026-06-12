function [gb,gt,gl,gr] = DeanGlow1BC(x,y)
% DeanGlow1BC testproblem 1 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%    Initialize Boundary Conditions for DeanGlow1 test problem
%
% Form the boundaries of the Dirichlet problem in a box.
% Here gb = bottom condition, gl = left cond., gr = right, gt = top.
% Used in poisson.m.  BOUNDARY CONDITIONS MUST BE CONTINUOUS
% make sure that if any of them are zero, that they are the length of x.

% gb is for u(x,0)
% gt is for u(x,endpoint)
% gl is for u(0,y)
% gr is for u(endpoint,y)
%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%
%
% Written by J.C. Meza - 2/10/10
% JCMeza@lbl.gov
%
%
% test problem 1
%
gb = exp(.5*x.^2);
gt = exp(.5*(x.^2+1));
gl = exp(.5*y.^2);
gr = exp(.5*(y.^2+1));

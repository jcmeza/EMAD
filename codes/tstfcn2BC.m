% Boundary conditions for poisson.m
% 
% Form the boundaries of the Dirichlet problem in a box.
% Here gb = bottom condition, gl = left cond., gr = right, gt = top.
% Used in poisson.m.  BOUNDARY CONDITIONS MUST BE CONTINUOUS
% make sure that if any of them are zero, that they are the length of x.
function [gb,gt,gl,gr] = tstfcn2BC(x,y)
% gb is for u(x,0)
% gt is for u(x,endpoint)
% gl is for u(0,y)
% gr is for u(endpoint,y)
%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%

gb = zeros(size(x));
gt = 0.5*(x.^2);
gl = sin(pi*y);
gr = (exp(pi*ones(size(x))) .* sin(pi*y))+ 0.5*(y.^2); % Note error in web page
%
% Written by J.C. Meza - 2/10/10
% JCMeza@lbl.gov

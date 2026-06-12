function [gb,gt,gl,gr] = DeanGlow4BC(x,y)
% DeanGlow4BC testproblem 4 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%    Initialize Boundary Conditions for DeanGlow4 test problem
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
% Written by J.C. Meza - 2/10/10
% JCMeza@lbl.gov
%
% test problem 4: g=0 for all x,y
%
gb = zeros(size(x));
gt = zeros(size(x));
gl = zeros(size(x));
gr = zeros(size(x));

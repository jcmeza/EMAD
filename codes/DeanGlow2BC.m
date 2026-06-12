function [gb,gt,gl,gr] = DeanGlow2BC(x,y)
% DeanGlow3BC testproblem 2 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%    Initialize Boundary Conditions for DeanGlow2 test problem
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
%
% test problem 2
%
tone = ones(size(x));
t1 = x.^2;
t2 = x.^2 + tone.^2;
t3 = y.^2;
t4 = y.^2 + tone.^2;
R = sqrt(2);
Rsq = R^2*ones(size(x));

gb = sqrt(Rsq - t1);
gt = sqrt(Rsq - t2);
gl = sqrt(Rsq - t3);
gr = sqrt(Rsq - t4);


function f = DeanGlow3(x,y)
% DEANGLOW3 testproblem 3 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%
% f = DeanGlow3(x,y)
%   
%   Input
%       x,y     x,y coordinates of mesh
%   Output
%       f       function evaluated at all interior points of the grid
% 
%   Notes
%       if f = 0, make sure f is a matrix of zeros, the size of x, NOT JUST ONE VALUE = 0!
%
%   Written by J.C. Meza - 2/10/10
%
%
t = sqrt(x.^2 + y.^2);
%
% test problem 3
%
f = (2/3)*(t.^3);
%
% for initial Psi need to compute sqrt(f)
%
f = sqrt(f);
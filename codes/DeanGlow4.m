function f = DeanGlow4(x,y)
% DEANGLOW4 testproblem 4 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%
% f = DeanGlow4(x,y)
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
%%
%
% test problem 4: f = 1, g=0 for all x,y, 
%
f = -ones(size(x));
function f = DeanGlow2(x,y)
% DEANGLOW2 testproblem 2 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%
% f = DeanGlow2(x,y)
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
%%
t = x.^2 + y.^2;
[m,n] = size(t);
%
% test problem 2
%
R = sqrt(2);
Rsq = R^2*ones(m,n);
f = Rsq ./ (Rsq - t).^2;
%
% for computing the initial Psi, need to compute sqrt(f)
%
f = sqrt(f);
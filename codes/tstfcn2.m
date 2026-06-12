function f = tstfcn2(x,y)
% function, f for poisson.m
%
% Assume x and y of same length.
% f is returned as a matrix, analyzed at all interior points of the grid
% if f = 0, make sure f is a matrix of zeros, the size of x, NOT JUST ONE
% VALUE = 0!
%
%
% Written by J.C. Meza - 2/10/10
% jcmeza@lbl.gov
%
f = x.^2 + y.^2;
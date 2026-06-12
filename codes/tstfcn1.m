function f = tstfcn1(x,y)
% function, f for poisson.m
%
% Assume x and y of same length.
% f is returned as a matrix, analyzed at all interior points of the grid
% if f = 0, make sure f is a matrix of zeros, the size of x, NOT JUST ONE
% VALUE = 0!
%
% Written by M. Harper Langston - 5/10/00
% harper@cims.nyu.edu
%
%f = exp(x.*y);
f = zeros(size(x));
%
% Written by J.C. Meza - 2/10/10
% test functions from Glowinski,Dean (2006)
% jcmeza@lbl.gov
%
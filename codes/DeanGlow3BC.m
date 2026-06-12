function [gb,gt,gl,gr] = DeanGlow3BC(x,y)
% DeanGlow3BC testproblem 3 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%    Initialize Boundary Conditions for DeanGlow3 test problem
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
% test problem 3
%
[m,n] = size(x);
tones = ones(size(x));
t1 = sqrt(x.^2);
t2 = sqrt(y.^2);
t3 = sqrt(x.^2 + tones.^2);
t4 = sqrt(tones.^2 + y.^2);

%
% test problem 3
%
%g = (2/3)*(t.^3);
%
% for initial Psi need to compute sqrt(f)
%
gb = (2/3)*(t1.^3);
gt = (2/3)*(t3.^3);
gl = (2/3)*(t2.^3);
gr = (2/3)*(t4.^3);

end
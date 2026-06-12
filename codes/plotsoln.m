function [psi,x1,x2] = plotsoln(iprob, m)
% PLOTSOLN  Plot solution to the Dean&Glowinski test problems
%
% [psi,x1,x2] = plotsoln(iprob,m)
%
% Written by J.C. Meza - 2/10/10
% test functions from Glowinski,Dean (2006)
% jcmeza@lbl.gov
%

%% Compute exact solution and plot it
%
% 
iplot = 0;
[psi,X,Y] = psiexact(iprob,m,iplot); % don't plot anything inside psiexact
mesh(X,Y,psi);

end
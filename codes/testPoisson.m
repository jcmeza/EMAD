%
%
% Test Poisson solver with some easy problems
% 
% JCMeza@lbl.gov
%
%
endpt   = 1;
m       = 64;
stencil = 5;

tic;
[usol,xmesh,ymesh] = SolvePoisson(@tstfcn2,@tstfcn2BC,m,endpt,stencil);
toc;
pause;

%
%Compute and plot exact solution
%

% Utrue for first test function: tstfcn1
%utrue = ymesh ./ ((1+xmesh).^2 + ymesh.^2);
% Utrue for second test function: tstfcn2
utrue = exp(pi*xmesh) .* sin(pi*ymesh) + 0.5*(xmesh.*ymesh).^2;


mesh(xmesh,ymesh,utrue);
xlabel('x'); ylabel('y'); zlabel('Exact solution')
%
%Compute and plot error
%
error = abs(usol-utrue);

mesh(xmesh,ymesh,error);
xlabel('x'); ylabel('y'); zlabel('Error')
err_nrm = norm(error);
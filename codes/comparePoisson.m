%
%
% Test Poisson solver with some easy problems
% 
% JCMeza@lbl.gov
%
%
endpt   = 1;
m       = 8;
stencil = 5;

tstfcn.name = 'tstfcn2';
tstfcn.func = @tstfcn2;
tstfcn.BC   = @tstfcn2BC;

tic;
[usol,xmesh,ymesh] = SolvePoisson(prob,m,endpt,stencil);
toc;
pause;

%
%Compute and plot solution from original version of code
%Only works for first tstfcn4, unless you also change ffunc and
%Form_Boundary

tic;
[usol2,xmesh,ymesh] = Oldpoisson(m,endpt,stencil);
toc;
pause;

mesh(xmesh,ymesh,usol2);
xlabel('x'); ylabel('y'); zlabel('Original solution');
pause;
%
%Compute and plot error
%
error = abs(usol-usol2);

mesh(xmesh,ymesh,error);
xlabel('x'); ylabel('y'); zlabel('Error');
err_nrm = norm(error);
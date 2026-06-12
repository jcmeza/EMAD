function [xsol,fval,grad,hessian,history,searchdir] = solve_RT_nips(rhotheta0,D,iNewton)
% SOLVE_RT Solve for (rho,theta) in 2D formulation of EMAD sub-problem 1 
%
%   [xsol,fval,grad,hessian,history,searchdir] = solve_RT(rhotheta0,D,iNewton)
%
%   Inputs:
%
%       rhotheta0   initial value for rho and theta stored in one vector
%       D           2x2 matrix of second derivatives of psi
%       iNewton     flag denoting whether to use Newton's method (!) or 
%                   BFGS (0)
%   Outputs:
%       xsol        2x1 vector solution of the optimization problem with
%               rho = xsol(1) and theta = xsol(2)
%       fval        function value at the solution
%       grad        gradient of the objective function at the solution
%       hessian     hessian of the objective function at the solution
%       history     structure containing history of optimization iterates
%       searchdir   structure containing search directions
%
 
%% Initialization
% Set up shared variables with OUTFUN used by fminunc
% to save iterates and plot them later
grad         = [];
hessian      = [];
history.x    = [];
history.fval = [];
searchdir    = [];
%
% Set optimization parameters
%
if (nargin < 3)
    iNewton = 1;  % default is to use Newton's method
end

rhotheta = rhotheta0
%
% Set the initial values of the parameters 
%
options.tol      = 1.e-8;
options.maxiter  = 150;
options.sigma    = .2;
options.tau      = .8;
%options.tau     = 0.99995;
%options.tau     = 0.95;
%Mu update formula: 1 - ElBakry, 2 - Argaez, 3 - Vanderbei
options.meritfcn = 1;  % Merit function
options.fid      = 1;


%% Plot the function values on a grid between xmin and xmax
% Plot contour map of function

xmin     =  -2;
xmax     =   2;
rhoplot   = xmin:.05:xmax;
thetaplot = xmin:.05:xmax;
[R,T]     = meshgrid(rhoplot,thetaplot);
Z         = fcnmongeampere(R,T,D);

colormap autumn
subplot(1,2,2), [C,h] = contourf(R,T,Z,12);
%clabel(C,h); % Useful for debugging, but clutters up the plot


%%
%
% Call the optimizer
%
%[xsol,fval,exitflag,output,grad,hessian] = fminunc(@jfunc,rhotheta,options);
[xsol, fval, constr, plotdata] = nipsx(rhotheta, ...
                                    @jinit, @jfcn, @jgrad, ...
                                    options,D);
if (iNewton) 
    title('Iteration History for EMAD: NIPS');
else
    title('Iteration History for EMAD: QN/BFGS');
end

%%
    function [j,g,H] = jfunc(rhotheta)
% jfunc - computation of j, Jacobian, and hessian for rho,theta form
%         ref: Equation ??? in Dean&Glowinski EMAD paper
%
% D is a 2x2 spd matrix of second derivatives of psi passed through the 
%   parameter list for solve_RT.
% f constant value for now
%
%
    f     = 1;  % Need to fix this!!!!

    d11   = D(1,1); d22 = D(2,2); d12 = D(1,2);

%
%  rho and theta are combined into one vector for the purposes of fminunc
%
    rho   = rhotheta(1);
    theta = rhotheta(2);

%% Compute jfunc

    t1 = 2*rho;
    t2 = 2*theta;

    cosh2rho   = cosh(t1);
    sinh2rho   = sinh(t1);
    cosh2theta = cosh(t2);
    sinh2theta = sinh(t2);

    term1 = (sqrt(f)/2)*(cosh2rho*cosh2theta + cosh2rho + cosh2theta - 1);
    term2 = (d11*exp(rho) + d22*exp(-rho))*cosh(theta);
    term3 = 2*d12*sinh(theta);

    j = term1 - term2 - term3;

%%
% the Jacobian of jfunc
%
    if nargout > 1
    
        dt3 = (d11*exp(rho) - d22*exp(-rho));
        dt4 = (d11*exp(rho) + d22*exp(-rho));

        g(1) = sqrt(f)*(1 + cosh2theta)*sinh2rho - dt3*cosh(theta);
        g(2) = sqrt(f)*(1 + cosh2rho)*sinh2theta - dt4*sinh(theta) - 2*d12*cosh(theta);
        g = g'; % Convert to column vector

%%
% Hessian of jfunc
%
        if nargout > 2
            f1  = 2*sqrt(f);
            H(1,1) = f1 * cosh2rho*(1+cosh2theta) - term2;
            H(1,2) = f1 * sinh2rho*sinh2theta - dt3*sinh(theta);
            H(2,1) = H(1,2); % ensure H is symmetric
            H(2,2) = f1 * cosh2theta*(1+cosh2rho) - term2 - term3;
        end
    end

    end % of jfunc
    function [f,h,g] = jfcn(rhotheta,varargin)
        f = jfunc(rhotheta);
        h = [];
        g = [];	
    end
    function [x, n, me, mi] = jinit(x0,varargin)
        n = 2; me = 0; mi = 0; 
        x = x0;
    end
    function [df,dh,dg] = jgrad(rhotheta,varargin)
        [f,df] = jfunc(rhotheta);
        df = df;
        dh = [];
        dg = [];
    end
%%
%
% Output function for plotting iterates
%

function stop = outfun(x,optimValues,state)
%
% outfun
% This function will be called at each iteration by fminunc. 
% For now, the iterates and search directions will be saved
% and plotted on top of the contour plot of the function values
%
stop = false;
 
     switch state
         case 'init'
             hold on
         case 'iter'
         % Concatenate current point and objective function
         % value with history. x must be a row vector.
           history.fval = [history.fval; optimValues.fval];
           history.x = [history.x; x];
         % Concatenate current search direction with 
         % searchdir.
         %searchdir = [searchdir;... 
         %               optimValues.searchdirection'];
           if (iNewton)
               subplot(1,2,2), plot(x(1),x(2),'o','LineWidth',2, ...
               'MarkerEdgeColor', 'k', ...
               'MarkerFaceColor', 'b', ...
               'MarkerSize', 6);
           else
               subplot(1,2,2), plot(x(1),x(2),'+','LineWidth',2, ...
               'MarkerEdgeColor', 'k', ...
               'MarkerFaceColor', 'b', ...
               'MarkerSize', 6);
           end
         % Label points with iteration number and add title.
           text(x(1)+.15,x(2),... 
                num2str(optimValues.iteration));
           xlabel('\rho','fontsize',18);
           ylabel('\theta','fontsize', 18);
         case 'done'

         otherwise
     end
end

end

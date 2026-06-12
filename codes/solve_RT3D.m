function [xsol,fval,grad,hessian,history,searchdir] = solve_RT3D(rhotheta0,B,iNewton)
% SOLVE_RT Solve for (rho,theta) in 2D formulation of EMAD sub-problem 1 
%
%   [xsol,fval,grad,hessian,history,searchdir] = solve_RT(rhotheta0,B,iNewton)
%
%   Inputs:
%
%       rhotheta0   initial value for rho and theta stored in one vector
%       B           3x3 matrix of second derivatives of psi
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
history.x = [];
history.fval = [];
searchdir = [];
%
% Set optimization parameters
%
if (nargin < 3)
    iNewton = 0;  % default is to use quasi-Newton's method
end

rhotheta = rhotheta0;

% Set options for fminunc
if (iNewton) % Solve using Newton's method
    options = optimset(...
    'GradObj','on', ...
    'outputfcn',@outfun, ...
    'TolFun', 1.e-9, ...
    'Hessian','on', ...
    'Display','iter-detailed', ...
    'LargeScale','on');
else % Solve using BFGS
    options = optimset('GradObj','on', ...
    'outputfcn',@outfun, ...
    'DerivativeCheck', 'on', ...
    'TolFun', 1.e-9, ...
    'Hessian','off', ...
    'HessUpdate','bfgs',...
    'Display','iter-detailed', ...
    'LargeScale','off');
end


%% Plot the function values on a grid between xmin and xmax
% Plot contour map of function

%xmin     =  -5;
%xmax     =   5;
%rhoplot   = xmin:.05:xmax;
%thetaplot = xmin:.05:xmax;
%[R,T]     = meshgrid(rhoplot,thetaplot);
%Z         = fcnmongeampere3D(R,T,D);

%colormap autumn
%subplot(1,2,2), [C,h] = contourf(R,T,Z,12);
%clabel(C,h); % Useful for debugging, but clutters up the plot


%%
%
% Call the optimizer
%
[xsol,fval,exitflag,output,grad,hessian] = fminunc(@jfunc3d,rhotheta,options);
if (iNewton) 
    title('Iteration History for EMAD: Newton');
else
    title('Iteration History for EMAD: QN/BFGS');
end

%%
    function [j,g,H] = jfunc3d(rhotheta)
%% jfunc3d - computation of j and Jacobian for rho,theta form
%         ref: Equations 2.2-2.12
%
% B is a 3x3 spd matrix passed in to solve_RT3D
% 
%
%  rho and theta are combined into one vector for the purposes of fminunc
%
    rho1  = rhotheta(1);
    rho2  = rhotheta(2);
    theta = rhotheta(3);
    phi   = rhotheta(4);
    psi   = rhotheta(5);
%% Assemble M

    exp_rho1 = exp(rho1);
    exp_rho2 = exp(rho2);
    exp_rho3 = exp(-(rho1+rho2));
    v = [exp_rho1 exp_rho2 exp_rho3];
    
    M = diag(v);
    
%% Assemble T

    costheta   = cos(theta);   sintheta = sin(theta);
    cosphi     = cos(phi);     sinphi   = sin(phi);
    cospsi     = cos(psi);     sinpsi   = sin(psi);
    
    T1 = [costheta*cosphi; costheta*sinphi; sintheta];
    T2 = [cospsi*sinphi + sinpsi*sintheta*cosphi; ...
          -cospsi*cosphi + sinpsi*sintheta*sinphi; ...
          -sinpsi*costheta ];
    T3 = [-sinpsi*sinphi + cospsi*sintheta*cosphi; ...
           sinpsi*cosphi + cospsi*sintheta*sinphi; ...
           -cospsi*costheta];
    T  = [T1 T2 T3];
    
%% Compute jfunc

    tr_BTMT = trace(B*(T*M*T'));
    vsq = v.^2;
    j = .5*(sum(vsq)) - tr_BTMT;

%%
% the Jacobian of jfunc
%
    if nargout > 1
    
        g = zeros(5,1);
        v1   = [exp_rho1 0 -exp(-(rho1+rho2))];
        M1   = diag(v1);
        g(1) = exp(2*rho1) - exp(-2*(rho1+rho2)) - trace(B*(T*M1*T'));
       
        v2   = [0 exp_rho2 -exp_rho3];
        M2   = diag(v2);
        g(2) = exp_rho2^2 - exp_rho3^2 - trace(B*(T*M2*T'));
              
        % Compute dT_dtheta
        dT_theta = [-sintheta*cosphi sinpsi*cosphi*costheta cospsi*cosphi*costheta; ...
                     -sintheta*sinphi sinpsi*sinphi*costheta cospsi*sinphi*costheta; ...
                     costheta sinpsi*sintheta cospsi*sintheta];
                 
        g(3) = -2*trace(B*(dT_theta*M*T'));
        
              
        % Compute dT_phi
        dT_phi = [ -sinphi*costheta cospsi*cosphi - sinpsi*sintheta*sinphi -sinpsi*cosphi - cospsi*sintheta*sinphi; ...
                    cosphi*costheta cospsi*sinphi + sinpsi*sintheta*cosphi -sinpsi*sinphi + cospsi*sintheta*cosphi; ...
                    0 0 0];                
        g(4) = -2*trace(B*(dT_phi*M*T'));
        
              
        % Compute dT_psi
        dT_psi = [0 -sinpsi*sinphi + cospsi*sintheta*cosphi -cospsi*sinphi - sinpsi*sintheta*cosphi; ...
                  0  sinpsi*cosphi + cospsi*sintheta*sinphi  cospsi*cosphi - sinpsi*sintheta*sinphi; ...
                  0 -cospsi*costheta sinpsi*costheta];
        g(5) = -2*trace(B*(dT_psi*M*T'));
%%
% Hessian of jfunc
%
        if nargout > 2
            disp('error: do not have second derivatives yet');

        end
    end

    end % of jfunc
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

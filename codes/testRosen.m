function [xsol,history,searchdir] = testRosen(x0)
% TSTROSEN Test calls to fminunc using Rosenbrock function
%
% Usage:
%   [xsol,history,searchdir] = tstrosen(x0)
%
% Input:
%   x0          initial point for optimization
%
% Outputs:
%
%   history     structure containing history of optimization iterates
%   searchdir   structure containing search directions
%

%
% clear figures
clf
 
% Set up shared variables with OUTFUN used by fminunc
% to save iterates and plot them later
history.x = [];
history.fval = [];
searchdir = [];

%
% Set optimization parameters
%

x = x0;
%
% Plot the function values on a grid between xmin and xmax
%
xmin     =  -1.5;
xmax     =   1.5;
x1 = xmin:.05:xmax;
x2 = xmin:.05:xmax;
[X,Y]     = meshgrid(x1,x2);
Z         = fcnrosen2(X,Y);
%
% Plot contour map of function
%
v = [0 .1 .5 1 5 10 20 50 100 200 500];
[C,h] = contour(X,Y,Z,v);
%clabel(C,h,'LabelSpacing', 72);
%colormap autumn
hold on
%
% Call the optimizer
%
% QN/BFGS version
%
    options = optimset(...
    'GradObj','on', ...
    'outputfcn',@outfun, ...
    'TolFun', 1.e-9, ...
    'Hessian','off', ...
    'HessUpdate','bfgs',...
    'Display','iter-detailed', ...
    'LargeScale','off');

%
% Newton version
%
    options = optimset(...
    'GradObj','on', ...
    'outputfcn',@outfun, ...
    'TolFun', 1.e-9, ...
    'Hessian','on', ...
    'Display','iter-detailed', ...
    'LargeScale','on');

[xsol,fval,exitflag,output,grad,hessian] = fminunc(@rosen2,x,options);

hold off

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
           %             optimValues.searchdirection'];
           plot(x(1),x(2),'o','LineWidth',2, ...
               'MarkerEdgeColor', 'k', ...
               'MarkerFaceColor', 'b', ...
               'MarkerSize', 3);
         % Label points with iteration number and add title.
           text(x(1)+.15,x(2),... 
                num2str(optimValues.iteration));
           xlabel('\rho','fontsize',18);
           ylabel('\theta','fontsize', 18);
           title('Iteration History for EMAD: QN/BFGS');
         case 'done'
             %hold
         otherwise
     end
end
function [f,g,H] = rosen2(x)

x1 = x(1);
x2 = x(2);

f= 100*(x2 - x1^2)^2 + (1-x1)^2;

if nargout > 1 % gradient required
    g = [-400*(x(2)-x(1)^2)*x(1)-2*(1-x(1));
        200*(x(2)-x(1)^2)];
    
    if nargout > 2 % Hessian required
        H = [1200*x(1)^2-400*x(2)+2, -400*x(1);
            -400*x(1), 200];  
    end

end
end
end

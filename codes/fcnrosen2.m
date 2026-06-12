function [f,g] = fcnrosen2(x1,x2)
%
% Matrix version of rosenbrock used for plotting purposes only
%
f= 100*(x2 - x1.^2).^2 + (1-x1).^2;
end

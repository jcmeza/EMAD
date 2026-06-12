% EMAD Toolbox README File J.C. Meza, J.M. Papapkonstantinou
% Version 0.5   19-Feb-2010
%
%   Instructions for running the current version of the Monge-Ampere
%   equation solver
%
%   Easy version:
%       type runme, which will run the first Dean&Glowinski test problem
%       using both a Newton and QN/BFGS opt. method
%
%       (i ,j) is the index into a matrix of size (NxN) and
%       N     is the number of grid points in the PDE grid used to solve the E-MAD problem.
%
A plot should show up showing the iteration history for the (2x2) optimization method 
%   corresponding to the (x,y) coordinate given by the (i,j) index 
%   Here's what the output should look like for one such exection
%
%>> [p] = solve_oneP(6,6,32)
%                                                        First-order 
% Iteration  Func-count       f(x)        Step-size       optimality
%     0           1          70.8652                           136
%     1           2           5.3308     0.00737504           8.83  
%     2           3          4.74336              1           7.66  
%     3           4          2.51296              1            2.8  
%     4           5          2.02826              1            1.2  
%     5           6          1.90425              1          0.552  
%     6           7          1.89744              1          0.544  
%     7           8          1.89422              1          0.515  
%     8           9          1.88325              1          0.359  
%     9          10           1.8739              1          0.187  
%    10          11          1.86869              1         0.0903  
%    11          12          1.86795              1         0.0159  
%    12          13          1.86791              1        0.00187  
%    13          14          1.86791              1       7.77e-05  
%    14          15          1.86791              1       2.09e-06  
%    15          16          1.86791              1        2.4e-08  
%
%Optimization completed: The first-order optimality measure, 1.754000e-10, is less 
%than the selected value of options.TolFun = 1.000000e-09.
%
%Optimization Metric                                          User Options
%relative norm(gradient Lagrangian) =   1.75e-10          TolFun =   1e-09 (selected)
%
%
%p =

%    1.0275    1.0275
%    1.0275    0.2362

%***************************************************************************
%
%Longer instructions:
%
%   solve_oneP calls several other functions to construct the necessary 
%       parameters needed to do one optimization solution.  They are:
%
%   solvePoisson computes the solution to 1 Poisson equation where you
%       give it the name (function handle) of the right hand side of the
%       Poisson equation and the B.C.
%
%   computeHess computes the Hessian of the resulting solution and stores it 
%       in 3 matrices of size NxN.
%
%   constructDij given the Hessian matrices, this picks out the
%       respective elements and constructs 1 2x2 Hessian matrix at the index
%       (i.e. the (x,y) coordinates corresponding to the (i,j) index)
%
%   solve_rhotheta computes the optimization solution using 1 Newton/Quasi-Newton 
%       method at the grid point specificed by the (i,j) index
%

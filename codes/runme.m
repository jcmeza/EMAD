%RUNME Run and compare Newton vs. QN/BFGS for one EMAD test problem
%

%% Initialization
% Set prob to Dean&Glow test problem 1
prob = getProb(4);

% Size of the grid will be N = m+1.  Tested for 4 <= m <= 256

m  = 32;

% Initialize (rho,theta). These can also be changed to suit
x0 = [0 0];

%% Set to your favorite grid points - but make sure that 1 <= i,j <= m;

i = 15;
j = 15;

%% Solve using Newton method
disp('Solution using Newton Method');
iNewton = 1;

p_newton = solve_oneP(prob,x0,i,j,m,iNewton)

pause;

%% Solve using QN/BFGS method
iNewton = 0;

p_bfgs = solve_oneP(prob,x0,i,j,m,iNewton)

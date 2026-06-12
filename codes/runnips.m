%RUNME Run and compare Newton vs. QN/BFGS for one EMAD test problem
%

%% Initialization
% Set prob to Dean&Glow test problem 1
prob = getProb(1);

% Size of the grid will be N = m+1.  Tested for 4 <= m <= 256

m  = 32;

% Initialize (rho,theta). These can also be changed to suit
x0 = [1.5 1];

%% Set to your favorite grid points - but make sure that 1 <= i,j <= m;

i = 7;
j = 7;

%% Solve using nips method
disp('Solution using NIPS');

solve_oneP_nips(prob,x0,i,j,m,iNewton);

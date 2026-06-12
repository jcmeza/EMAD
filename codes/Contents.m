% EMAD Toolbox (J.C. Meza,J.M. Papakonstantinou)
% Version 0.5 21-Feb-2010
%
% Files
%   comparePoisson - Test Poisson solver with some easy problems
%   computeHess    - Compute Hessian of psi defined on grid specified by xmesh,ymesh
%   constructDij   - Construct 1 D2(Psi) matrix at the grid point (i,j)
%   DeanGlow1      - testproblem 1 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow1BC    - DeanGlow1BC testproblem 1 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow2      - testproblem 2 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow2BC    - DeanGlow3BC testproblem 2 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow3      - testproblem 3 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow3BC    - DeanGlow3BC testproblem 3 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow4      - testproblem 4 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   DeanGlow4BC    - DeanGlow4BC testproblem 4 from Dean & Glowinski, ETNA 22, 71-96 (2006)
%   fcnmongeampere - MongeAmpere - computation of j and Jacobian
%   fcnrosen2      - Matrix version of rosenbrock used for plotting purposes only
%   Form_Gamma     - Forms gamma matrix used in the Fast Poisson solver
%   Form_Right     - Form right-hand side of the Poisson problem in a box
%   getProb        - GETPROB(iprob) Return fields corresponding to the ith test problem
%   initPsi        - Compute the initial psi used in solution of EMAD
%   Modified_Right - Written by M. Harper Langston - 5/10/00
%   mongeampere    - MongeAmpere - computation of j and Jacobian
%   plotsoln       - Plot solution to the Dean&Glowinski test problems
%   readme         - EMAD Toolbox README File J.C. Meza, J.M. Papapkonstantinou
%   Papapkonstantinou (jpapa@rice.edu) 
%   runplot        - Compute j function and plot it on a grid between xmin and xmax
%   solve_oneP     - Computes the solution for the tensor P at one grid point (i,j)
%   solve_RT       - Solve for (rho,theta) in 2D formulation of EMAD sub-problem 1 
%   solvePoisson   - Use Fast Poisson solver to solve 1 Poisson eqn on unit sq.
%   Sparse_Solve   - Solve Ax=b, where A is sparse, called by solvePoisson
%   testPoisson    - Test Poisson solver with some easy problems
%   tstfcn1        - function, f for poisson.m
%   tstfcn1BC      - Boundary conditions for poisson.m
%   tstfcn2        - function, f for poisson.m
%   tstfcn2BC      - Boundary conditions for poisson.m
%   tstfcn4        - function, f for poisson.m
%   tstfcn4BC      - Boundary conditions for poisson.m
%   psiexact       - Compute one of the exact solutions to the Dean&Glowinski test problems
%   runme          - Run and compare Newton vs. QN/BFGS for one EMAD test problem
%   compDet        - Compute the determinant of D2(Psi)
%   drosen         - 
%   rosen          - 
%   rosen2         - 
%   rosenbrock     - Calculate objective f
%   testRosen      - TSTROSEN Test calls to fminunc using Rosenbrock function

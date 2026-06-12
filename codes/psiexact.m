function [psi,X,Y,D11,D12,D22] = psiexact(iprob,m,iplot)
% PSIEXACT Compute one of the exact solutions to the Dean&Glowinski test problems
%
% [psi,X,Y,D11,D12,D22] = psiexact(iprob,m)
%
%   Inputs
%       iprob   integer between 1 and 4 denoting which test problem
%       m       number of grid points (in the interior)
%       iplot   set to 1 if you want a plot of psi and derivatives
%
%   Outputs
%       psi         psi(x,y)
%       X,Y         mesh useful for plotting the function psi after output
%       D11,D12,D22 second derivatives of psi at each of the grid points, 
%                   representing Dxx, Dxy, Dyy respectively
%
% Written by J.C. Meza (JCMeza@lbl.gov)  2/10/2010
%

%% Initialization
%
% By definition all of the test problems are on the unit square, so 
% endpt should be set to 1
%
endpt = 1;
h1 = endpt/(m+1);  h2 = endpt/(m+1);
x1 = 0:h1:endpt;  
x2 = 0:h2:endpt;

[X,Y] = meshgrid(x1,x2);

D11 = zeros(m,m);
D22 = zeros(m,m);
D12 = zeros(m,m);

t     = X.^2 + Y.^2;

prob = getProb(iprob);

%% Compute exact psi and the second derivatives

switch prob.name
    case 'DeanGlow1',
%   
% Dean&Glowinski test problem 1
%

    psi  = exp(.5*t);
    Dh11 = (1+X.^2) .* psi; % Dxx at all the grid points (interior+boundary)
    Dh22 = (1+Y.^2) .* psi; % Dxy at all the grid points
    Dh12 = (X.*Y) .* psi;   % Dyy at all the grid points

    case 'DeanGlow2',
%
% Dean&Glowinski test problem 2
%

        R = sqrt(2) + .1;
        Rsq = R^2*ones(m,m);
        psi = sqrt(Rsq - t);

    case 'DeanGlow3',
%
% Dean&Glowinski test problem 3
%

        psi = (2/3) * sqrt(t.^3);

    case 'DeanGlow4',
%
% Dean&Glowinski test problem 4
%
        psi = ones(m,m);
%
% Only have 4 test problems right now
%
    otherwise
        error('Unknown test problem');
        
end
%%
% Now pick off just the values at the interior points
%
[n,n] = size(psi);
D11 = Dh11(2:n-1,2:n-1);
D22 = Dh22(2:n-1,2:n-1);
D12 = Dh12(2:n-1,2:n-1);

%% Plot results

if iplot 
    
    subplot(2,2,1), mesh(X,Y,psi);
    subplot(2,2,2), mesh(X,Y,Dh11);
    subplot(2,2,3), mesh(X,Y,Dh12);
    subplot(2,2,4), mesh(X,Y,Dh22);
end

end
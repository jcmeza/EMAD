% RUNPLOT Compute j function and plot it on a grid between xmin and xmax
%
%

%% Initialization
%
xmin     =  -2;
xmax     =   2;
rhoplot   = xmin:.01:xmax;
thetaplot = xmin:.01:xmax;

% generate random 2x2 spd matrix just for plotting purposes
% This can be changed to suit your needs

D           = rand(2,2);
D           = D*D';

[R,T]     = meshgrid(rhoplot,thetaplot);

%% Compute j function
%
Z         = fcnmongeampere(R,T,D);

%% Plot contour map of function
%
[C,h] = contourf(R,T,Z,12);
caxis([-20 20]);
%clabel(C,h); % add values to contour levels
colormap autumn;
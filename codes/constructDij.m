function [D] = constructDij(D11,D12,D22,i,j)
% CONSTRUCTDIJ  Construct 1 D2(Psi) matrix at the grid point (i,j)
%
%   D = constructDij(D11,D12,D22,i,j)
%
%   Written by J.C. Meza (JCMeza@lbl.gov)   2/10/2010
%

%%
D(1,1) = D11(i,j);
D(1,2) = D12(i,j);
D(2,1) = D12(i,j);
D(2,2) = D22(i,j);

end

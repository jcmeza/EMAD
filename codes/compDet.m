function detD = compDet(D11,D12,D22,xmesh,ymesh)
% COMPDET Compute the determinant of D2(Psi)
%
%   detD = compDet(D11,D12,D22,xmesh,ymesh)
%
%

[n,p] = size(xmesh);

[m,q] = size(D11);
detD  = zeros(m,m);
xint  = xmesh(2:n-1,2:n-1);
yint  = ymesh(2:n-1,2:n-1);

for i=1:m
    for j=1:m
        D = constructDij(D11,D12,D22,i,j);
        detD(i,j) = det(D);
    end
end

%% Plot determinant

mesh(xint,yint,detD);

end


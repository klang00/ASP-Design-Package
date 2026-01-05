% CentDifGrad computes the numerical gradient of the connectivity cost function
% using a central finite differences.
%
% Inputs:
%   centers - A 2D array of node coordinates (Nx3), where each row represents a node
%             and columns correspond to spatial dimensions (x, y, z).
%   Dias    - A matrix or structure representing pairwise distances or connectivity constraints.
%   N       - An integer specifying the number of nodes or elements in the system.
%   pGap    - A scalar or vector parameter controlling penalty or gap tolerance in connectivity.
%   epsilon - A small scalar step size used for finite difference approximation.
%
% Output:
%   Gradient - A row vector of size [1, 3*N] containing the gradient of the
%              connectivity cost with respect to each coordinate of each node.
%
% Method:
%   The function perturbs each coordinate of each node by a small amount (epsilon)
%   and evaluates the change in the connectivity cost. It computes the gradient
%   using the central difference formula:
%       ∂C/∂x ≈ (C(x + ε/2) - C(x - ε/2)) / ε
%   The result is scaled by 1e-9 to normalize or adjust units.

function [Gradient] = CentDifGrad(centers,Dias,N,pGap,epsilon)

X0 = centers;
Dims = length(X0);
Gradient = zeros(1,3.*Dims);
for k = 1:3
    for n = 1:Dims
        Step = epsilon.*1e-9; % convert to units of meters
        Xp = X0;
        Xp(n,k) = Xp(n,k) + Step./2;
        Xm = X0;
        Xm(n,k) = Xm(n,k) - Step./2;

        Yp = ConnectivityCost(Xp,Dias,N,pGap);
        Ym = ConnectivityCost(Xm,Dias,N,pGap);

        Gradient(n + (k-1).*Dims) = (Yp - Ym) ./ (epsilon);
    end
end